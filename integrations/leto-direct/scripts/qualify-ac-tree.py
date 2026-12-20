"""Same-host baseline/candidate AC solver timings and DHAT heap evidence.

SciPy independently stamps complex nodal equations from physical branches.
The fixture deck and the oracle derive from the same declared R/L/C values,
not from Electra's assembled matrix. Timing excludes parsing and CSV output;
DHAT includes the entire single-solve process, identical for both revisions.
"""
from __future__ import annotations

import argparse
import csv
import io
import json
import math
import os
from pathlib import Path
import random
import statistics
import subprocess
import sys

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "scripts"))
from allocation_resource import parse_dhat_profiles

FREQUENCY = 1000.0
REPORTED_BASE = "f381d714f569ca4d46df76fba8f4502e323c0152"


class NumericalMismatch(AssertionError):
    """A structurally valid solution disagrees with the independent oracle."""


def stable_tree(count):
    rng = random.Random(161)
    edges = [("R", "drive", "n0", 1.0)]
    for i in range(count):
        node = f"n{i}"
        # A grounded resistor and capacitor at each node keep the tree
        # dissipative and the pivot magnitudes comfortably bounded.
        edges.append(("R", node, "0", rng.uniform(10.0, 20.0)))
        edges.append(("C", node, "0", rng.uniform(1e-7, 1e-6)))
        if i:
            edges.append(("R", node, f"n{(i - 1) // 2}", rng.uniform(1.0, 2.0)))
    return edges


def resonant_tree(count, capacitance):
    edges = [
        ("R", "hub", "0", 1.0),
        ("L", "drive", "leaf", 1e-3),
        ("C", "hub", "leaf", capacitance),
    ]
    for i in range(count - 2):
        node = f"n{i}"
        edges.extend([("R", "hub", node, 1000.0), ("R", node, "0", 1000.0)])
    return edges


def admittance(kind, value):
    if isinstance(value, str):
        assert value.endswith("u")
        value = float(value[:-1]) * 1e-6
    omega = 2 * math.pi * FREQUENCY
    if kind == "R":
        return 1 / value
    if kind == "L":
        return 1 / (1j * omega * value)
    if kind == "C":
        return 1j * omega * value
    raise ValueError(kind)


def make_case(path, edges):
    fixed = {"0": 0j, "drive": 1 + 0j}
    labels = sorted({node for _, a, b, _ in edges for node in (a, b)} - fixed.keys())
    slots = {name: i for i, name in enumerate(labels)}
    rows, cols, values = [], [], []
    rhs = np.zeros(len(labels), dtype=complex)
    lines = ["V1 drive 0 AC 1"]
    for i, (kind, a, b, value) in enumerate(edges):
        literal = value if isinstance(value, str) else f"{value:.17g}"
        lines.append(f"{kind}{i} {a} {b} {literal}")
        y = admittance(kind, value)
        for node, other in [(a, b), (b, a)]:
            if node not in slots:
                continue
            row = slots[node]
            rows.append(row)
            cols.append(row)
            values.append(y)
            if other in slots:
                rows.append(row)
                cols.append(slots[other])
                values.append(-y)
            else:
                rhs[row] += y * fixed[other]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    matrix = coo_matrix((values, (rows, cols)), shape=(len(labels), len(labels))).tocsc()
    expected = spsolve(matrix, rhs)
    assert np.all(np.isfinite(expected)), "nonfinite independent sparse reference"
    return fixed, labels, expected


def parse_success(proc, edges, fixture, count, repeats):
    fixed, labels, reference = fixture
    rows = list(csv.DictReader(io.StringIO(proc.stdout)))
    actual = {
        row["node"]: complex(float(row["real_V"]), float(row["imag_V"]))
        for row in rows
    }
    assert len(rows) == len(actual) == count + len(fixed)
    assert set(actual) == set(labels) | set(fixed)
    assert all(actual[name] == value for name, value in fixed.items())
    voltage = np.array([actual[name] for name in labels])
    try:
        np.testing.assert_allclose(voltage, reference, rtol=2e-12, atol=1e-13)
    except AssertionError as err:
        raise NumericalMismatch(str(err)) from err
    # Check physical branch currents independently, not only A @ V - b.
    currents = {name: [] for name in labels}
    for kind, a, b, value in edges:
        amps = admittance(kind, value) * (actual[a] - actual[b])
        if a in currents:
            currents[a].append(amps)
        if b in currents:
            currents[b].append(-amps)
    worst = 0.0
    for name, terms in currents.items():
        imbalance = abs(complex(math.fsum(z.real for z in terms), math.fsum(z.imag for z in terms)))
        scale = math.fsum(abs(z) for z in terms)
        if not math.isfinite(imbalance) or imbalance > 1e-12 + 1e-10 * scale:
            raise NumericalMismatch(f"{name}: branch KCL {imbalance} A, scale {scale}")
        worst = max(worst, imbalance)
    if count <= 129 and not worst < 1e-12:
        raise NumericalMismatch(f"worst branch KCL {worst} A is not below 1e-12 A")
    times = [int(line.split("=", 1)[1]) for line in proc.stderr.splitlines() if line.startswith("solver_ns=")]
    reported = [float(line.split("=", 1)[1]) for line in proc.stderr.splitlines() if line.startswith("max_kcl_A=")]
    assert len(times) == repeats and all(t > 0 for t in times)
    assert len(reported) == 1 and math.isfinite(reported[0]) and reported[0] >= 0
    return {
        "samples_ns": times,
        "worst_voltage_error_V": float(np.max(np.abs(voltage - reference))),
        "worst_independent_KCL_A": worst,
        "reported_KCL_A": reported[0],
    }


def run(binary, deck, warmups, repeats, prefix=()):
    return subprocess.run(
        [*prefix, str(binary), str(deck), str(FREQUENCY), str(warmups), str(repeats)],
        capture_output=True, text=True, timeout=120,
    )


def profile(binary, deck, output_prefix, edges, fixture, count, outcome):
    path = output_prefix.with_suffix(".json")
    log = output_prefix.with_suffix(".log")
    proc = run(
        binary, deck, 0, 1,
        (
            "valgrind", "--tool=dhat", "--mode=heap",
            f"--dhat-out-file={path}", f"--log-file={log}",
        ),
    )
    output_prefix.with_suffix(".stderr").write_text(proc.stderr, encoding="utf-8")
    if outcome == "solver-error":
        assert proc.returncode != 0 and "KCL" in proc.stderr, proc.stderr
    else:
        assert proc.returncode == 0, proc.stderr
        try:
            parse_success(proc, edges, fixture, count, 1)
        except NumericalMismatch:
            assert outcome == "numerical-mismatch"
        else:
            assert outcome == "success"
    totals = parse_dhat_profiles([path], 1)
    # DHAT's per-program-point bytes at global maximum sum to the peak
    # simultaneous live heap, unlike the sum of individual point maxima.
    document = json.loads(path.read_text())
    peak = sum(int(p.get("gb", 0)) for p in document["pps"])
    assert 0 < peak <= totals["allocated_bytes"], (peak, totals)
    totals["peak_live_heap_bytes"] = peak
    return totals


def qualify_case(args, output, name, edges, count, weak):
    directory = output / name
    directory.mkdir()
    deck = directory / "network.cir"
    fixture = make_case(deck, edges)
    binaries = {"base": args.base, "candidate": args.candidate}
    result = {"nodes": count, "weak_pivot_case": weak, "base": {}, "candidate": {}}
    for revision, binary in binaries.items():
        proc = run(binary, deck, 0, 1)
        result[revision]["returncode"] = proc.returncode
        (directory / f"{revision}-validation.stderr").write_text(proc.stderr, encoding="utf-8")
        if proc.returncode:
            # Only a baseline weak-pivot failure is expected; do not silently
            # accept parse errors, crashes or bad candidate outcomes.
            assert revision == "base" and weak and count > 128 and "KCL" in proc.stderr, proc.stderr
            result[revision]["outcome"] = "solver-error"
            result[revision]["failure"] = proc.stderr.strip()
        else:
            try:
                result[revision].update(parse_success(proc, edges, fixture, count, 1))
            except NumericalMismatch as err:
                if revision != "base" or not weak or count <= 128:
                    raise
                result[revision]["outcome"] = "numerical-mismatch"
                result[revision]["failure"] = str(err)
            else:
                result[revision]["outcome"] = "success"
                result[revision]["samples_ns"] = []
    # Alternate order in successive groups on this exact runner, warm each
    # process, and collect multiple measured solves on a pre-parsed fixture.
    for round_no in range(5):
        order = tuple(binaries) if round_no % 2 == 0 else tuple(reversed(binaries))
        for revision in order:
            if result[revision]["outcome"] != "success":
                continue
            proc = run(binaries[revision], deck, 2, 5)
            assert proc.returncode == 0, proc.stderr
            measured = parse_success(proc, edges, fixture, count, 5)
            result[revision]["samples_ns"].extend(measured["samples_ns"])
    for revision, binary in binaries.items():
        entry = result[revision]
        if entry["outcome"] == "success":
            entry["median_solver_ns"] = statistics.median(entry["samples_ns"])
        entry["dhat"] = profile(binary, deck, directory / revision, edges, fixture, count, entry["outcome"])
    return result


def check_resource_budget(cases):
    failures = []
    for name, case in cases.items():
        if case["weak_pivot_case"]:
            # Successful fallback and failed unpivoted solves are different
            # operations. Their timings are retained, never ratio-gated.
            continue
        base, candidate = case["base"], case["candidate"]
        cap = 1.25 if case["nodes"] >= 1023 else 1.50
        if candidate["median_solver_ns"] > cap * base["median_solver_ns"]:
            failures.append(f"{name}: solve median regression > {cap}x")
        for metric in ["allocations", "allocated_bytes", "peak_live_heap_bytes"]:
            ceiling = 1.10 * base["dhat"][metric]
            if candidate["dhat"][metric] > ceiling:
                failures.append(f"{name}: {metric} regression > 1.10x")
    # 8191/1023 is approximately eight; allow allocator granularity and
    # process overhead, but prohibit superlinear memory growth.
    for topology in ("stable", "weak-detuned"):
        low = cases[f"{topology}-1023"]["candidate"]["dhat"]
        high = cases[f"{topology}-8191"]["candidate"]["dhat"]
        for metric in ["allocations", "allocated_bytes", "peak_live_heap_bytes"]:
            if high[metric] > 10.0 * low[metric]:
                failures.append(f"{topology} 1023->8191: {metric} growth > 10x")
    if os.environ.get("BASE_REVISION") == REPORTED_BASE:
        if all(cases[f"weak-{kind}-129"]["base"]["outcome"] == "success" for kind in ("tiny", "detuned")):
            failures.append("reported baseline defect was not reproduced in either 129-node case")
    return failures


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", type=Path, required=True)
    parser.add_argument("--candidate", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.base = args.base.resolve()
    args.candidate = args.candidate.resolve()
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    cases = {}
    configurations = [
        (f"stable-{n}", stable_tree(n), n, False) for n in (129, 1023, 8191)
    ]
    for n in (128, 129):
        for label, cap in (("tiny", "25.33029591058444u"), ("detuned", "25.330296u")):
            configurations.append((f"weak-{label}-{n}", resonant_tree(n, cap), n, True))
    for n in (1023, 8191):
        configurations.append((f"weak-detuned-{n}", resonant_tree(n, "25.330296u"), n, True))
    receipt = output / "results.json"
    for name, edges, count, weak in configurations:
        cases[name] = qualify_case(args, output, name, edges, count, weak)
        # Preserve receipts even if a later case raises.
        receipt.write_text(json.dumps({"cases": cases}, indent=2) + "\n", encoding="utf-8")
    failures = check_resource_budget(cases)
    report = {"cases": cases, "budget_failures": failures}
    receipt.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report, indent=2))
    if failures:
        raise RuntimeError("; ".join(failures))


if __name__ == "__main__":
    main()
