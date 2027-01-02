"""Regression for a changed manifest that leaves an old version in the release plan."""
import json
from pathlib import Path
import re
import tomllib
import unittest

ROOT = Path(__file__).resolve().parents[2]

def declared(root):
    """Version of every workspace crate that may be published."""
    workspace = tomllib.loads((root / "Cargo.toml").read_text(encoding="utf-8"))["workspace"]
    versions = {}
    for member in workspace["members"]:
        package = tomllib.loads((root / member / "Cargo.toml").read_text(encoding="utf-8"))["package"]
        if package.get("publish", True) is False:
            continue
        version = package["version"]
        inherited = isinstance(version, dict)
        versions[package["name"]] = workspace["package"]["version"] if inherited else version
    return versions


def planned(root):
    """Versions in the plan of the release workflow, a folded block of JSON."""
    text = (root / ".github" / "workflows" / "rust-release.yml").read_text(encoding="utf-8")
    plans = re.findall(r"cohort-json: >-\n((?:[ ]+\S.*(?:\n|$))+)", text)
    if len(plans) != 1:
        raise ValueError(f"{len(plans)} release plans")
    return json.loads(plans[0])


class ReleaseCohort(unittest.TestCase):
    def test_field_requires_the_first_board_with_stackup(self):
        path = ROOT / "crates/electra-board-field/Cargo.toml"
        requirement = tomllib.loads(path.read_text())["dependencies"]["electra-board"]["version"]
        # Workspace paths hide whether the lowest allowed registry version has stackup.
        self.assertGreaterEqual(tuple(map(int, requirement.split("."))), (0, 13, 2))

    def test_the_plan_names_the_version_of_every_manifest(self):
        self.assertEqual(planned(ROOT), declared(ROOT))


if __name__ == "__main__":
    unittest.main()
