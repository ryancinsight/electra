"""Regression for root version advances leaving standalone path locks stale."""
import importlib.util
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest


script = Path(__file__).resolve().parents[1] / "verify-release-packages.py"
sys.path.insert(0, str(script.parent))
spec = importlib.util.spec_from_file_location("verify_release_packages", script)
verifier = importlib.util.module_from_spec(spec)
spec.loader.exec_module(verifier)


class IntegrationLocks(unittest.TestCase):
    def test_only_local_candidates_follow_the_workspace_version(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            integration = root / "integrations" / "fixture"
            integration.mkdir(parents=True)
            (integration / "Cargo.toml").touch()
            lock = integration / "Cargo.lock"
            local = '[[package]]\nname="electra-network"\nversion="0.9.1"\n'
            registry = local + 'source="registry+https://github.com/rust-lang/crates.io-index"\n'
            members = {"electra-network": {"version": "0.9.2"}}
            lock.write_text(local + registry, encoding="utf-8")
            with self.assertRaisesRegex(ValueError, r"fixture/Cargo.lock: electra-network 0\.9\.1"):
                verifier.check_integration_lock_versions(root, members)
            lock.write_text(local.replace("0.9.1", "0.9.2") + registry, encoding="utf-8")
            verifier.check_integration_lock_versions(root, members)
