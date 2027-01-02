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
         ("w40", 201, 1), ("200", 201, 1), ("w200", 201, 1)]
HEAP = ("rows", "allocations", "reallocations", "requested", "peak", "retained", "blocks")


def build(root, label, out):
    lib = out / ("baseline" if label == "prior" else label) / "release"
    subprocess.run(["cargo", "build", "--release", "--locked", "--lib", "-p",
                    "electra-circuit", "--target-dir", lib.parent], cwd=root, check=True)
    flags = ["rustc", "--edition=2024", "-O", "-L", f"dependency={lib / 'deps'}",
             "--extern", f"electra_circuit={lib / 'libelectra_circuit.rlib'}",
             "scripts/transient-probe.rs"]
    if label != "baseline":
        flags += ["--cfg", "packed"]
    paths = []
    for heap in (False, True):
        name = label + ("-heap" if heap else "-time")
        exe = out / (name + (".exe" if os.name == "nt" else ""))
        subprocess.run(flags + (["--cfg", "heap"] if heap else []) + ["-o", exe], check=True)
        paths.append(exe)
    return paths


def timing(builds, case, repeats):
    # Longer, time-symmetric blocks on short matching and coupled solves. Split the two
    # builds evenly between the outer and inner positions over 32 blocks.
    symmetric = case in ("match220", "kpulse")
    if symmetric:
        repeats = max(64, repeats)
    pairs, batches = [], []
    for i in range(32):
        order = [0, 1, 1, 0] if symmetric else [0, 1]
        if i % 2:
            order = [1 - j for j in order]
        times = [int(subprocess.check_output([builds[j][0], case, str(repeats)]).split()[0])
                 for j in order]
        batches.append(times)
        pairs.append([sum(t for k, t in zip(order, times) if k == j) / order.count(j)
                      for j in (0, 1)])
    return repeats, pairs, batches


def compare(builds, label, out, failures):
    for case, rows, repeats in CASES:
        if label == "prior" and case not in ("match220", "kpulse", "200", "w200"):
            continue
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
                failures.append(f"{label} {case} increased {field}")
        # Eliminate both per-row buffers, replacing them with two flat arrays.
        target = 2 * (rows - 1) if label == "baseline" else 0
        if old["blocks"] - new["blocks"] < target:
            failures.append(f"{label} {case} retained per-row buffers")
        repeats, pairs, batches = timing(builds, case, repeats)
        ratios = sorted(b / a for a, b in pairs)
        # Same sign interval and guard as qualify-windings.py.
        if ratios[10] > 1.03:
            failures.append(f"{label} {case} sustained runtime regression")
        report = dict(case=case, baseline=label, solves_per_batch=repeats, trace=sha256(traces[0]).hexdigest(), heap=heaps,
                      ratio=[ratios[10], median(ratios), ratios[21]])
        print(json.dumps(report), flush=True)
        report["paired_ns"] = pairs
        report["ordered_batches_ns"] = batches
        name = case if label == "baseline" else f"prior-{case}"
        (out / f"{name}.json").write_text(json.dumps(report, indent=2))


def qualify(base, out):
    out.mkdir(parents=True, exist_ok=True)
    failures = []
    owned = build(base, "baseline", out)
    candidate = build(Path.cwd(), "candidate", out)
    compare([owned, candidate], "baseline", out, failures)
    compare([build(base, "prior", out), candidate], "prior", out, failures)
    if failures:
        raise RuntimeError(", ".join(failures))


if __name__ == "__main__":
    qualify(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve())
