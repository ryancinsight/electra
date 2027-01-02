"""Check Atlas ownership of direct dependencies and bound inherited dependencies."""
import argparse
import json
from pathlib import Path
import subprocess
import tomllib

ROOT = Path(__file__).resolve().parents[1]
REGISTRY = "registry+https://github.com/rust-lang/crates.io-index"
WORKSPACE = {"electra-network", "electra-graph", "electra-quantum", "electra-logic", "electra-circuit", "electra-ac", "electra-schematic", "electra-board", "electra-board-field", "electra-review", "electra-va", "electra-va-circuit"}
PROVIDERS = {"athena-core": "athena", "aequitas": "aequitas", "eunomia": "eunomia", "horae-time": "horae", "proteus-mat": "proteus", "tyche-core": "tyche"}
# The default policy records exact parent, registry artifact and upstream
# repository. The strict policy permits no exceptions, including these.
INHERITED = {
    ("typenum", "1.20.1"): (
        "aequitas", "https://github.com/paholg/typenum",
        "b6f5e870be6c3b371b77fe0ee0bafb859fa4964b4404c27de1d380043c4dda20",
    ),
    ("libm", "0.2.16"): (
        "eunomia", "https://github.com/rust-lang/compiler-builtins",
        "b6d2cec3eae94f9f509c767b45932f1ada8350c4bdb85af2fcab4a3c14807981",
    ),
}


def inherited_edge(metadata, packages, package, lock):
    key = package["name"], package["version"]
    owner, repository, checksum = INHERITED[key]
    parents = {packages[node["id"]]["name"] for node in metadata["resolve"]["nodes"]
               if package["id"] in node["dependencies"]}
    if parents != {owner}:
        raise SystemExit(f"Unexpected parents for {key}: {sorted(parents)}")
    if package["repository"] != repository or lock.get(key) != checksum:
        raise SystemExit(f"Unreviewed registry identity for {key}")


def check(metadata, strict):
    packages = {p["id"]: p for p in metadata["packages"]}
    members = set(metadata["workspace_members"])
    if {packages[mid]["name"] for mid in members} != WORKSPACE:
        raise SystemExit("Electra workspace membership changed")
    with (ROOT / "Cargo.lock").open("rb") as source:
        lock = {(p["name"], p["version"]): p.get("checksum")
                for p in tomllib.load(source)["package"] if p.get("source") == REGISTRY}
    inherited = set()
    for pid, package in packages.items():
        name, version = package["name"], package["version"]
        if pid in members:
            expected = ROOT / "crates" / name / "Cargo.toml"
            if Path(package["manifest_path"]).resolve() != expected or package["source"] is not None:
                raise SystemExit(f"Unexpected workspace source for {name}")
            # Include optional, build, dev, renamed and platform-specific declarations.
            for dep in package["dependencies"]:
                if dep["name"] not in WORKSPACE | PROVIDERS.keys():
                    raise SystemExit(f"External direct dependency: {name} -> {dep['name']}")
            continue
        if package["source"] != REGISTRY:
            raise SystemExit(f"Unreviewed provider source: {pid}")
        if name in PROVIDERS:
            if package["repository"] != f"https://github.com/ryancinsight/{PROVIDERS[name]}":
                raise SystemExit(f"Unrecognized Atlas repository: {pid}")
        elif (name, version) in INHERITED:
            inherited_edge(metadata, packages, package, lock)
            inherited.add((name, version))
        else:
            raise SystemExit(f"Unreviewed transitive package: {pid}")
    if strict and inherited:
        raise SystemExit("Non-Atlas transitive packages: " + ", ".join(
            f"{name}@{version}" for name, version in sorted(inherited)))
    if not strict and inherited != INHERITED.keys():
        raise SystemExit(f"Retire stale dependency exemptions: {sorted(INHERITED.keys() - inherited)}")
    print(f"{len(members)} Electra packages, {len(packages)-len(members)-len(inherited)} Atlas provider packages, "
          f"{len(inherited)} inherited third-party package versions; 0 external direct dependencies")


def check_direct_adapter(metadata, strict):
    member, = metadata["workspace_members"]
    packages = {p["id"]: p for p in metadata["packages"]}
    adapter = packages[member]
    providers = {"leto", "leto-ops"}
    if adapter["name"] != "electra-leto-direct" or {d["name"] for d in adapter["dependencies"]} != providers | {"electra-circuit", "electra-ac"}:
        raise SystemExit("Unexpected direct provider in the Leto qualification workspace")
    for package in packages.values():
        name = package["name"]
        if name in providers and package["repository"].removesuffix(".git") != "https://github.com/ryancinsight/leto":
            raise SystemExit(f"Unexpected Leto provider repository for {name}")
        if package["id"] == member:
            continue
        if name in WORKSPACE:
            if Path(package["manifest_path"]).resolve() != ROOT / "crates" / name / "Cargo.toml":
                raise SystemExit(f"Unexpected local circuit dependency {name}")
        elif package["source"] != REGISTRY:
            raise SystemExit(f"Unexpected dependency source for {name}")
    inherited = [p for p in packages.values() if not (p["repository"] or "").startswith("https://github.com/ryancinsight/")]
    if strict and inherited:
        raise SystemExit(f"{len(inherited)} non-Atlas transitive package versions in the Leto qualification workspace")
    print(f"Leto qualification workspace: {len(packages)} locked packages, "
          f"{len(inherited)} inherited third-party versions, 0 external direct dependencies")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--strict-transitive", action="store_true",
                        help="require zero third-party packages anywhere in the graph")
    parser.add_argument("--leto-direct", action="store_true", help="audit the opt-in Leto qualification workspace")
    args = parser.parse_args()
    workspace = ROOT / "integrations" / "leto-direct" if args.leto_direct else ROOT
    metadata = json.loads(subprocess.check_output([
        "cargo", "metadata", "--format-version", "1", "--locked", "--offline", "--all-features"
    ], cwd=workspace, text=True))
    (check_direct_adapter if args.leto_direct else check)(metadata, args.strict_transitive)
