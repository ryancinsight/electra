"""Regenerate coupled-winding references with ngspice 44.2, in a scratch directory."""
import argparse
from pathlib import Path
import subprocess
import tempfile
import math

CASES = {
    "match220": ("tran 100n 10u 0 0.5n", "v(left) v(right) i(V1) i(V2)", 101, 5),
    "match180": ("ac lin 41 160k 200k", "v(out) i(V1)", 41, 5),
    "match1meg": ("tran 20n 5u 0 0.2n", "v(out) i(V1)", 251, 3),
    "kpulse": ("tran 1n 200n 0 10p", "v(c) i(L1) i(L2)", 201, 4),
}


def generate(name, root, output):
    command, vectors, rows, cols = CASES[name]
    text = (root / (name + ".cir")).read_text()
    prefix, _ = text.rsplit("\n." + command.split()[0], 1)
    linearize = "linearize " + vectors if command.startswith("tran") else ""
    source = f"""{prefix}
.options reltol=1e-9 abstol=1e-14 vntol=1e-11 itl4=200
.control
set numdgt=15
set wr_singlescale
{command}
{linearize}
wrdata ref.dat {vectors}
quit
.endc
.end
"""
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp)
        (path / "input.cir").write_text(source)
        subprocess.run(["ngspice", "-n", "-b", "input.cir"], cwd=tmp, check=True)
        data = [line.split() for line in (path / "ref.dat").read_text().splitlines()]
        if len(data) != rows or any(len(v) != cols or not all(map(math.isfinite, map(float, v))) for v in data):
            raise ValueError(f"{name} malformed reference")
        (output / (name + ".dat")).write_text("".join(" ".join(v) + "\n" for v in data))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    for case in CASES:
        generate(case, Path(__file__).resolve().parents[1] / "examples/nonlinear", args.output)
