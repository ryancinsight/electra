"""Compare owned baseline and packed output with one probe and separate heap runs."""
from hashlib import sha256
import json
import os
from pathlib import Path
from statistics import median
import subprocess
import sys

# Case, number of rows, solves per timed batch. Every fixture has both V and I.
CASES = [("rc", 10001, 6), ("match220", 101, 12), ("match1meg", 251, 12),
         ("kpulse", 201, 16), ("10", 201, 3), ("40", 201, 1),
         ("w40", 201, 1), ("200", 201, 1)]
HEAP = ("rows", "allocations", "reallocations", "requested", "peak", "retained", "blocks")


def build(root, label, out):
    lib = out / label / "release"
    subprocess.run(["cargo", "build", "--release", "--locked", "--lib", "-p",
                    "electra-circuit", "--target-dir", lib.parent], cwd=root, check=True)
    flags = ["rustc", "--edition=2024", "-O", "-L", f"dependency={lib / 'deps'}",
             "--extern", f"electra_circuit={lib / 'libelectra_circuit.rlib'}",
             "scripts/transient-probe.rs"]
    if label == "candidate":
        flags += ["--cfg", "packed"]
    paths = []
    for heap in (False, True):
        name = label + ("-heap" if heap else "-time")
        exe = out / (name + (".exe" if os.name == "nt" else ""))
        subprocess.run(flags + (["--cfg", "heap"] if heap else []) + ["-o", exe], check=True)
        paths.append(exe)
    return paths


def qualify(base, out):
    out.mkdir(parents=True, exist_ok=True)
    builds = [build(base, "baseline", out), build(Path.cwd(), "candidate", out)]
    failures = []
    for case, rows, repeats in CASES:
        # Both binaries read the same candidate fixtures. Compare the complete
        # stream including names, float bits, solver statistics and residuals.
        traces = [subprocess.check_output([exe, case, "dump"]) for exe, _ in builds]
        if traces[0] != traces[1] or len(traces[0].splitlines()) != rows + 1:
            raise RuntimeError(f"{case} waveform, sample count or solver work changed")
        heaps = []
        for _, exe in builds:
            values = list(map(int, subprocess.check_output([exe, case, "1"]).split()))
            if len(values) != len(HEAP) or values[0] != rows:
                raise RuntimeError(f"{case} malformed allocation report")
            heaps.append(dict(zip(HEAP, values)))
        old, new = heaps
        for field in ("peak", "retained", "requested", "allocations", "reallocations"):
            if new[field] > old[field]:
                failures.append(f"{case} increased {field}")
        # Eliminate both per-row buffers, replacing them with two flat arrays.
        if old["blocks"] - new["blocks"] < 2 * (rows - 1):
            failures.append(f"{case} retained per-row buffers")
        pairs = []
        for i in range(32):
            order = builds if i % 2 == 0 else builds[::-1]
            times = [int(subprocess.check_output([exe, case, str(repeats)]).split()[0])
                     for exe, _ in order]
            pairs.append(times if i % 2 == 0 else times[::-1])
        ratios = sorted(b / a for a, b in pairs)
        # Same sign interval and guard as qualify-windings.py.
        if ratios[10] > 1.03:
            failures.append(f"{case} sustained runtime regression")
        report = dict(case=case, trace=sha256(traces[0]).hexdigest(), heap=heaps,
                      ratio=[ratios[10], median(ratios), ratios[21]])
        print(json.dumps(report), flush=True)
        report["paired_ns"] = pairs
        (out / f"{case}.json").write_text(json.dumps(report, indent=2))
    if failures:
        raise RuntimeError(", ".join(failures))


if __name__ == "__main__":
    qualify(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve())
