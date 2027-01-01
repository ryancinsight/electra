"""Audit the actual all-features graph and its inherited edge policy."""

import importlib.util
import json
from pathlib import Path
import subprocess
import unittest

SCRIPT = Path(__file__).resolve().parents[1] / "check-dependencies.py"
spec = importlib.util.spec_from_file_location("audit", SCRIPT)
audit = importlib.util.module_from_spec(spec)
spec.loader.exec_module(audit)


class Closure(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.metadata = json.loads(
            subprocess.check_output(
                [
                    "cargo",
                    "metadata",
                    "--format-version",
                    "1",
                    "--locked",
                    "--offline",
                    "--all-features",
                ],
                cwd=audit.ROOT,
                timeout=60,
            )
        )

    def test_no_dormant_permissions(self):
        actual = {
            (p["name"], p["version"])
            for p in self.metadata["packages"]
            if p["name"] not in audit.WORKSPACE | audit.PROVIDERS.keys()
        }
        self.assertEqual(set(audit.INHERITED), actual)

    def test_strict_rejects_every_external_package(self):
        external = sorted(
            f"{p['name']}@{p['version']}"
            for p in self.metadata["packages"]
            if p["name"] not in audit.WORKSPACE | audit.PROVIDERS.keys()
        )
        audit.check(self.metadata, False)
        if external:
            with self.assertRaises(SystemExit) as result:
                audit.check(self.metadata, True)
            self.assertEqual(
                str(result.exception),
                "Non-Atlas transitive packages: " + ", ".join(external),
            )
        else:
            audit.check(self.metadata, True)

    def test_inherited_edges_require_the_exact_parent_and_checksum(self):
        packages = {p["id"]: p for p in self.metadata["packages"]}
        for package in packages.values():
            key = package["name"], package["version"]
            if key not in audit.INHERITED:
                continue
            owner, _, checksum = audit.INHERITED[key]
            with self.subTest(edge=key):
                with self.assertRaisesRegex(SystemExit, "registry identity"):
                    audit.inherited_edge(self.metadata, packages, package, {})
                others = {
                    pid: p for pid, p in packages.items() if p["name"] != owner
                }
                nodes = self.metadata["resolve"]["nodes"]
                without_parent = {
                    "resolve": {"nodes": [n for n in nodes if n["id"] in others]}
                }
                with self.assertRaisesRegex(SystemExit, "Unexpected parents"):
                    audit.inherited_edge(without_parent, others, package, {key: checksum})
