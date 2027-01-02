"""Exercise the selected checkout as an external, allocation-metered Rust consumer."""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--debug", action="store_true", help="use the development profile")
    args = parser.parse_args()
    scripts = Path(__file__).resolve().parent
    root = scripts.parent
    with tempfile.TemporaryDirectory(prefix="electra-frontend-") as temp:
        project = Path(temp)
        (project / "src").mkdir()
        shutil.copyfile(scripts / "frontend-probe.rs", project / "src/main.rs")
        # Cargo only prunes unrelated workspace packages and adds the consumer.
        shutil.copyfile(root / "Cargo.lock", project / "Cargo.lock")
        manifest = """[workspace]
[package]
name = "frontend-probe"
edition = "2024"
version = "0.0.0"
publish = false
[dependencies]
"""
        for name in ["electra-ac", "electra-circuit"]:
            path = json.dumps(str(root / "crates" / name))
            manifest += f"{name} = {{ path = {path} }}\n"
        (project / "Cargo.toml").write_text(manifest, encoding="utf-8")
        env = os.environ.copy()
        env.setdefault("CARGO_TARGET_DIR", str(root / "target"))
        command = ["cargo", "run", "--manifest-path", str(project / "Cargo.toml")]
        if not args.debug:
            command.append("--release")
        subprocess.run(command, check=True, cwd=root, env=env)


if __name__ == "__main__":
    main()
