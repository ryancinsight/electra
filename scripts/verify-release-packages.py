"""Verify release archives with the Cargo toolchain used for Electra qualification."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import tarfile
import tomllib


ROOT = Path(__file__).resolve().parents[1]
CARGO = ["cargo", "+1.97.0"]
REGISTRY = "registry+https://github.com/rust-lang/crates.io-index"


def sha256(path):
    with path.open("rb") as archive:
        return hashlib.file_digest(archive, "sha256").hexdigest()


def command(*args):
    return subprocess.check_output(args, cwd=ROOT, text=True, timeout=600).strip()


def check_integration_lock_versions(root, members):
    """Reject old versions of path-sourced workspace crates in standalone integrations."""
    errors = []
    for manifest in sorted((root / "integrations").glob("*/Cargo.toml")):
        lock_path = manifest.with_name("Cargo.lock")
        with lock_path.open("rb") as lock:
            for package in tomllib.load(lock)["package"]:
                name = package["name"]
                if package.get("source") is None and name in members:
                    expected = members[name]["version"]
                    if package["version"] != expected:
                        errors.append(f"{lock_path.relative_to(root).as_posix()}: {name} "
                                      f"{package['version']} (expected {expected})")
    if errors:
        raise ValueError("stale workspace versions in integration locks:\n" + "\n".join(errors))


def verify(revision, supplied):
    head = command("git", "rev-parse", "--verify", "HEAD")
    if revision != head or command("git", "status", "--porcelain", "--untracked-files=no"):
        raise ValueError("use a clean checkout of the full reviewed commit")
    meta = json.loads(command(*CARGO, "metadata", "--no-deps", "--locked", "--format-version", "1"))
    members = {p["name"]: p for p in meta["packages"] if p["id"] in meta["workspace_members"]}
    check_integration_lock_versions(ROOT, members)
    files = {name: f"{name}-{p['version']}.crate" for name, p in members.items()}
    if set(files.values()) != {p.name for p in supplied.glob("*.crate")}:
        raise ValueError("candidate directory must contain exactly the workspace archives")
    rebuilt = Path(meta["target_directory"]) / "package"
    if rebuilt.resolve() == supplied.resolve():
        raise ValueError("preserve candidate archives outside Cargo's package output")
    digests = {name: sha256(supplied / archive) for name, archive in files.items()}
    subprocess.run([*CARGO, "package", "--workspace", "--locked", "--offline"], cwd=ROOT,
                   check=True, timeout=600)
    lock = tomllib.loads(command("git", "show", f"{head}:Cargo.lock"))
    locked = {(p["name"], p["version"], p.get("source")): p.get("checksum") for p in lock["package"]}
    for name, filename in files.items():
        if digests[name] != sha256(rebuilt / filename):
            raise ValueError(f"{filename}: supplied bytes differ from rebuilt archive")
    reports = []
    for name, filename in sorted(files.items()):
        # Only inspect Cargo's own output after comparing the complete compressed archive.
        prefix = filename.removesuffix(".crate")
        with tarfile.open(rebuilt / filename, "r:gz") as archive:
            vcs = json.load(archive.extractfile(f"{prefix}/.cargo_vcs_info.json"))
            package_lock = tomllib.loads(archive.extractfile(f"{prefix}/Cargo.lock").read().decode())
        directory = Path(members[name]["manifest_path"]).parent.relative_to(ROOT).as_posix()
        if vcs["git"]["sha1"] != head or vcs["git"].get("dirty") or vcs["path_in_vcs"] != directory:
            raise ValueError(f"{filename}: unexpected Git revision, path or dirty source")
        for p in package_lock["package"]:
            key = p["name"], p["version"], p.get("source")
            if p["name"] in members and p["name"] != name:
                expected = digests[p["name"]]
                source_version = members[p["name"]]["version"]
                if key[1:] != (source_version, REGISTRY) or p.get("checksum") != expected:
                    raise ValueError(f"{filename}: dependency differs from candidate {p['name']}")
            elif key not in locked or p.get("checksum") != locked[key]:
                raise ValueError(f"{filename}: unreviewed package {key}")
        reports.append(f"{digests[name]}  {filename}  {len(package_lock['package'])} locked packages")
    print("\n".join(reports))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("revision", help="full reviewed Git commit")
    parser.add_argument("directory", type=Path, help="separately retained candidate .crate archives")
    args = parser.parse_args()
    verify(args.revision, args.directory)
