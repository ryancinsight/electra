"""Compare the same workload on two Electra builds, with separate DHAT runs."""

import json
import math
from pathlib import Path
from statistics import median
import subprocess
import sys

from allocation_resource import parse_dhat_profiles

CASES = {
    "pair": 6000, "group32": 100, "bank128": 40, "kpulse": 64,
    "match180": 200, "match220": 8, "match1meg": 8,
}
SAMPLES = {"kpulse": 201, "match1meg": 251, "match220": 101}


def build(tree, out, name):
    subprocess.run(["cargo", "build", "--release", "--locked", "--lib", "-p",
                    "electra-circuit"], cwd=tree, check=True)
    lib = tree / "target/release"
    binary = out / name
    flags = ["rustc", "--edition=2024", "-O", "-L", f"dependency={lib}/deps",
             "--extern", f"electra_circuit={lib}/libelectra_circuit.rlib"]
    subprocess.run([*flags, "scripts/winding-probe.rs", "-o", binary], check=True)
    if name == "candidate":
        source = out / "typed.rs"
        code = """use electra_circuit::{Dimensionless,
                     transient::circuit::{Inductor, SwitchedNetlist}};
pub fn couple(n:&mut SwitchedNetlist, a:Inductor,b:Inductor) {
    n.couple(a,b,Dimensionless::from_base(0.5)).unwrap();
}"""
        command = [*flags, "--crate-type=lib", source, "--out-dir", out]
        source.write_text(code)
        subprocess.run(command, check=True)
        source.write_text(code.replace("Dimensionless", "Inductance"))
        bad = subprocess.run(command, capture_output=True, text=True)
        (out / "dimension.log").write_text(bad.stderr)
        if bad.returncode == 0 or "E0308" not in bad.stderr:
            raise RuntimeError("an inductance must fail the dimensionless type check")
    return binary


def trace(binary, case, out, samples):
    text = subprocess.check_output([binary, case, "0"], text=True)
    (out / f"{binary.name}-{case}.txt").write_text(text)
    stats, *values = text.splitlines()
    if len(values) != samples:
        raise ValueError("incomplete waveform")
    return list(map(int, stats.split())), [list(map(float, v.split())) for v in values]


def profile(binary, case, out):
    path = out / f"{binary.name}-{case}.json"
    subprocess.run(["valgrind", "--tool=dhat", "--quiet", f"--dhat-out-file={path}",
                    binary, case, "1"], check=True, stdout=subprocess.DEVNULL)
    totals = parse_dhat_profiles([path], 1)
    totals["peak_bytes"] = sum(p["gb"] for p in json.loads(path.read_text())["pps"])
    return totals


def main(base, out):
    builds = [build(base, out, "baseline"), build(Path.cwd(), out, "candidate")]
    failures = []
    for case, repeats in CASES.items():
        report = {}
        if case in SAMPLES:
            count = SAMPLES[case]
            (sa, a), (sb, b) = [trace(binary, case, out, count) for binary in builds]
            report["steps_rejections_newton"] = [sa, sb]
            diffs = [abs(x-y) for row, other in zip(a, b, strict=True)
                     for x, y in zip(row, other, strict=True)]
            report["max_abs_change_si"] = max(diffs)
            if not all(math.isfinite(d) and d <= 1e-6 for d in diffs) or sb[3] > 1.02 * sa[3]:
                failures.append(f"{case} waveform or iteration regression")
        heap = [profile(binary, case, out) for binary in builds]
        report["heap"] = heap
        for key in ("allocated_bytes", "allocations", "peak_bytes"):
            if heap[0][key] <= 0 or heap[1][key] > 1.01 * heap[0][key]:
                failures.append(f"{case} {key} regression")
        pairs = []
        for i in range(32):
            times = [int(subprocess.check_output([binary, case, str(repeats)]))
                     for binary in (builds if i % 2 == 0 else builds[::-1])]
            pairs.append(times if i % 2 == 0 else times[::-1])
        ratios = sorted(y/x for x, y in pairs)
        # 11th and 22nd order statistics give a two-sided 95% sign interval.
        report["ratio_low_median_high"] = [ratios[10], median(ratios), ratios[21]]
        print(case, report, flush=True)
        report["paired_ns"] = pairs
        (out / f"{case}.json").write_text(json.dumps(report, indent=2, allow_nan=False))
        if ratios[10] > 1.03:
            failures.append(f"{case} lower ratio exceeds 1.03")
    if failures:
        raise RuntimeError(", ".join(failures))


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve())
