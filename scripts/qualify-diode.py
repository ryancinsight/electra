"""Compare prepared junction evaluation against a base checkout on the same host."""
import json
import math
from pathlib import Path
import statistics
import subprocess
import sys
import tempfile


def build(root, binary, candidate):
    target = binary.parent / (binary.name + "-target")
    subprocess.run(
        ["cargo", "build", "--release", "--locked", "-p", "electra-circuit", "--lib",
         "--target-dir", target], cwd=root, check=True,
    )
    lib = target / "release"
    subprocess.run(
        ["rustc", "--edition=2024", "-O", Path(__file__).with_name("diode-profile.rs"),
         "-L", f"dependency={lib / 'deps'}",
         "--extern", f"electra_circuit={lib / 'libelectra_circuit.rlib'}",
         *(["--cfg", "candidate"] if candidate else []), "-o", binary], check=True,
    )


def measure(binary):
    ns, current, slope = map(float, subprocess.check_output([binary], text=True).split())
    if not all(math.isfinite(x) and x > 0 for x in (ns, current, slope)):
        raise ValueError("invalid measurement")
    return ns, current, slope


def compare(folder):
    base, head = folder / "base", folder / "candidate"
    build(Path(sys.argv[1]).resolve(), base, False)
    build(Path(__file__).resolve().parents[1], head, True)
    ratios = []
    for i in range(13):  # Warm up once, then alternate which executable runs first.
        order = (base, head) if i % 2 else (head, base)
        results = {binary: measure(binary) for binary in order}
        a, b = results[base], results[head]
        if any(not math.isclose(x, y, rel_tol=1e-11) for x, y in zip(a[1:], b[1:])):
            raise ValueError(f"junction sums disagree: {a} vs {b}")
        if i:
            ratios.append(b[0] / a[0])
            print(json.dumps(dict(pair=i, base_ns=a[0], candidate_ns=b[0], ratio=ratios[-1])))
    median = statistics.median(ratios)
    print(f"Median paired candidate/base time per point = {median:.5f}")
    # The base has no nominal constructor. Report its new cost separately.
    setup = [float(subprocess.check_output([head, "--prepare"], text=True)) for _ in range(8)]
    if not all(math.isfinite(x) and x > 0 for x in setup):
        raise ValueError("invalid preparation time")
    print(f"Median nominal junction preparation = {statistics.median(setup[1:]):.3f} ns/model")
    if median > 1.10:
        raise SystemExit("prepared junction evaluation regressed by more than 10%")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as temp:
        compare(Path(temp))
