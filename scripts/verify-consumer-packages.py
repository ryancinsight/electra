"""Verify a clean consumer graph against published archives and the reviewed Electra source."""
import argparse
import json
from pathlib import Path
import re
import subprocess
import tarfile
import tomllib

from release_identity import REGISTRY, check_vcs, sha256

PROVIDERS = {
    "cfd-1d": ("electra-network",),
    "kwavers-driver": ("electra-board", "electra-network"),
}


def check_archive(package, directory, locked):
    name, version = package["name"], package["version"]
    key = name, version, REGISTRY
    if package["source"] != REGISTRY or key not in locked:
        raise ValueError(f"{name} {version}: expected the crates.io source in the resolved graph and lock")
    path = directory / f"{name}-{version}.crate"
    digest = sha256(path)
    if digest != locked[key]:
        raise ValueError(f"{path.name}: archive checksum differs from the resolved lock")
    return path, digest


def verify(metadata, lock, consumer, version, revision, directory):
    packages = {p["id"]: p for p in metadata["packages"]}
    selected = [p for p in packages.values() if p["name"] == consumer]
    if len(selected) != 1:
        raise ValueError(f"expected exactly one resolved {consumer} package")
    package, = selected
    node = next(n for n in metadata["resolve"]["nodes"] if n["id"] == package["id"])
    direct = [
        packages[dep["pkg"]] for dep in node["deps"]
        if any(kind["kind"] is None for kind in dep["dep_kinds"])
    ]
    locked = {
        (p["name"], p["version"], p.get("source")): p.get("checksum")
        for p in lock["package"]
    }
    path, digest = check_archive(package, directory, locked)
    reports = [f"{digest}  {path.name}"]
    for name in PROVIDERS[consumer]:
        matches = [dep for dep in direct if dep["name"] == name]
        if len(matches) != 1 or matches[0]["version"] != version:
            raise ValueError(f"{consumer}: expected exactly one direct {name} {version}")
        path, digest = check_archive(matches[0], directory, locked)
        with tarfile.open(path, "r:gz") as archive:
            prefix = path.name.removesuffix(".crate")
            vcs = json.load(archive.extractfile(f"{prefix}/.cargo_vcs_info.json"))
        check_vcs(vcs, revision, f"crates/{name}", path.name)
        reports.append(f"{digest}  {path.name}")
    return reports


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("consumer", choices=PROVIDERS)
    parser.add_argument("manifest", type=Path, help="standalone qualification workspace Cargo.toml")
    parser.add_argument("version", help="exact reviewed Electra crate version")
    parser.add_argument("revision", help="full reviewed Electra Git commit")
    parser.add_argument("directory", type=Path, help="directory containing the registry .crate archives")
    args = parser.parse_args()
    if re.fullmatch(r"[a-f0-9]{40}", args.revision) is None:
        parser.error("revision must be the complete 40-character Git SHA")
    manifest = args.manifest.resolve()
    command = [
        "cargo", "+1.97.0", "metadata", "--format-version", "1", "--locked", "--offline",
        "--all-features", "--manifest-path", str(manifest),
    ]
    metadata = json.loads(subprocess.check_output(command, cwd=manifest.parent, timeout=600))
    if Path(metadata["workspace_root"]).resolve() != manifest.parent:
        parser.error("manifest must identify the standalone qualification workspace")
    with manifest.with_name("Cargo.lock").open("rb") as file:
        lock = tomllib.load(file)
    for line in verify(metadata, lock, args.consumer, args.version, args.revision, args.directory):
        print(line)


if __name__ == "__main__":
    main()
