"""Measure a standalone consumer against checkout and staged package sources."""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import tomllib

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--baseline", type=Path, help="compare an older checkout")
parser.add_argument("--archives", type=Path, help="also check cargo package output")
args = parser.parse_args()
here = Path(__file__).resolve().parent
root = here.parent


def execute(source, mode):
    print(mode, source, flush=True)
    env = os.environ.copy()
    env.pop("VA_BASELINE", None)
    if mode == "baseline":
        env["VA_BASELINE"] = "1"
    deps = {}
    revision = subprocess.check_output(
        ["git", "rev-parse", "HEAD"], cwd=root, text=True, timeout=30).strip()
    embedded = mode == "baseline" and not (source / "crates/electra-va-circuit").exists()
    names = ["electra-va", "electra-circuit"]
    if not embedded:
        names.append("electra-va-circuit")
    if mode == "archives":
        names.append("electra-ac")
    for name in names:
        path = source / "crates" / name
        if mode == "archives":
            manifest = root / "crates" / name / "Cargo.toml"
            version = tomllib.loads(manifest.read_text())["package"]["version"]
            path = source / f"{name}-{version}"
            vcs = json.loads((path / ".cargo_vcs_info.json").read_text())["git"]
            if vcs.get("dirty") or vcs["sha1"] != revision:
                raise ValueError(f"expected clean {revision} archive, found {vcs}")
        deps[name] = json.dumps(str(path.resolve(strict=True)))
    with tempfile.TemporaryDirectory(prefix="va-consumer-") as scratch:
        project = Path(scratch)
        env["CARGO_TARGET_DIR"] = str(project / "target")
        (project / "src").mkdir()
        shutil.copyfile(here / "va-probe.rs", project / "src/main.rs")
        manifest = f'''[workspace]
[package]
name = "va-consumer"
version = "0.1.0"
edition = "2024"
publish = false
[features]
embedded = []
meter = ["dep:stats_alloc"]
[dependencies]
tracing = "=0.1.44"
tracing-subscriber = "=0.3.24"
stats_alloc = {{ version = "=0.1.10", optional = true }}
electra-va = {{ path = {deps["electra-va"]} }}
electra-circuit = {{ path = {deps["electra-circuit"]} }}
'''
        if not embedded:
            manifest += f'electra-va-circuit = {{ path = {deps["electra-va-circuit"]} }}\n'
        if mode == "archives":
            # The staged Circuit and adapter must resolve the same staged AC.
            manifest += '[patch.crates-io]\n'
            for name in ["electra-va", "electra-circuit", "electra-ac"]:
                manifest += f'{name} = {{ path = {deps[name]} }}\n'
        (project / "Cargo.toml").write_text(manifest)
        for flags in (["--features", "meter"], ["--locked"]):
            if embedded:
                flags.extend(["--features", "embedded"])
            subprocess.run(["cargo", "run", "--release", *flags], cwd=project,
                           env=env, timeout=420, check=True)


if args.baseline:
    execute(args.baseline, "baseline")
execute(root, "candidate")
if args.archives:
    execute(args.archives, "archives")
