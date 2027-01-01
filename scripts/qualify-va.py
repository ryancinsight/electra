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
    for name in ["electra-va", "electra-circuit"]:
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
meter = ["dep:stats_alloc"]
[dependencies]
tracing = "=0.1.44"
tracing-subscriber = "=0.3.24"
stats_alloc = {{ version = "=0.1.10", optional = true }}
electra-va = {{ path = {deps["electra-va"]} }}
electra-circuit = {{ path = {deps["electra-circuit"]} }}
'''
        if mode == "archives":
            # The staged Circuit manifest names its unpublished provider by version.
            manifest += f'[patch.crates-io]\nelectra-va = {{ path = {deps["electra-va"]} }}\n'
        (project / "Cargo.toml").write_text(manifest)
        for flags in (["--features", "meter"], ["--locked"]):
            subprocess.run(["cargo", "run", "--release", *flags], cwd=project,
                           env=env, timeout=420, check=True)


if args.baseline:
    execute(args.baseline, "baseline")
execute(root, "candidate")
if args.archives:
    execute(args.archives, "archives")
