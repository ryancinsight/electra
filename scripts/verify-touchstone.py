"""Generate independent two-port measurements with scikit-rf and exercise Electra.

Run with scikit-rf 2.3.0 and NumPy 2.6.0. The comparison consumer is external
to the seven-package workspace so test telemetry stays out of its dependency graph.
"""

import argparse
import json
from pathlib import Path
import shutil
import subprocess
import tempfile

import numpy as np
import skrf as rf

from touchstone.standards import generate


ROOT = Path(__file__).resolve().parents[1]


def measurements(directory):
    rng = np.random.default_rng(464)
    count = 4096
    frequencies = rf.Frequency.from_f(np.arange(1, count + 1), unit="MHz")

    def perturbation():
        def part():
            return rng.uniform(-1, 1, (count, 2, 2))

        return (part() + 1j * part()) / 16

    fixture = rf.Network(
        frequency=frequencies, s=perturbation() + np.array([[0, 0.5], [0.5j, 0]]), z0=50
    )
    samples = perturbation() * 3
    samples[::4, 1, 0] = 0
    samples[1::4, 0, 1] = 0
    device = rf.Network(frequency=frequencies, s=samples, z0=50)
    for name, data in (
        ("fixture", fixture),
        ("dut", device),
        ("left", fixture**device),
        ("right", device**fixture),
    ):
        data.write_touchstone(str(directory / name), form="ri", skrf_comment=False)
    device.renormalize([25.0, 75.0])
    np.savetxt(directory / "norm.txt", device.s.reshape(count, 4).copy().view(float))


def verify(version):
    with tempfile.TemporaryDirectory() as temp:
        root = Path(temp)
        measurements(root)
        generate(root)
        library = json.dumps(str(ROOT / "crates" / "electra-ac"))
        dep = json.dumps("=" + version) if version else "{path = " + library + "}"
        (root / "Cargo.toml").write_text(
            f"""
[package]
name = "rf-differential"
version = "0.1.0"
edition = "2024"
publish = false

[dependencies]
electra-ac = {dep}
tracing = "=0.1.45"
tracing-subscriber = "=0.3.24"

[[test]]
name = "oracle"
path = "oracle.rs"
[[test]]
name = "calibration"
path = "calibration.rs"
""",
            encoding="utf-8",
        )
        if not version:
            shutil.copy(ROOT / "Cargo.lock", root)
        shutil.copy(ROOT / "scripts" / "touchstone" / "calibration.rs", root)
        shutil.copy(ROOT / "scripts" / "touchstone" / "oracle.rs", root)
        subprocess.run(
            [
                "cargo",
                "test",
                "--release",
                "--manifest-path",
                str(root / "Cargo.toml"),
                "--",
                "--no-capture",
            ],
            cwd=ROOT,
            check=True,
            timeout=180,
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--registry-version")
    verify(parser.parse_args().registry_version)
