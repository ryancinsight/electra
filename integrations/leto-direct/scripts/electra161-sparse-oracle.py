#!/usr/bin/env python3
"""Independent sparse MNA oracle for Electra #161.

No Electra internals: stamp passive branch admittances directly in SI units,
solve free-node equations with SuperLU, compare with an independently derived
two-equation closed-form solution, and optionally compare actual CLI voltages
and branch KCL. Without --solver only oracle results are reported.
"""
import argparse
import csv
import io
import json
import math
from pathlib import Path
import subprocess
import tempfile

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu


def cases():
    for hz, inductance, capacitance, cap_literal in [
        (1_000.0, 1e-3, 25.33029591058444e-6, "25.33029591058444u"),
        (1_000.0, 1e-3, 25.330296e-6, "25.330296u"),
        (1_000.0, 1e-3, 25.3302958e-6, "25.3302958u"),
        (1_000.0, 1e-3, 50e-6, "50u"),
        (1.0 / math.tau, 1.0, 1.0, "1"),
    ]:
        for leaves in (126, 127, 511):
            for leaf_first in (False, True):
                for add_loop in (False, True):
                    yield hz, inductance, capacitance, cap_literal, leaves, leaf_first, add_loop


def prepare(case):
    hz, inductance, capacitance, cap_literal, leaves, leaf_first, add_loop = case
    omega = math.tau * hz
    # (netlist line, endpoints, admittance)
    resistor = ("R0 hub 0 1", "hub", "0", 1.0)
    inductor = (f"L1 in leaf {inductance}", "in", "leaf", -1j / (omega * inductance))
    branches = [inductor, resistor] if leaf_first else [resistor, inductor]
    branches += [(f"C1 hub leaf {cap_literal}", "hub", "leaf", 1j * omega * capacitance)]
    for i in range(1, leaves + 1):
        branches += [
            (f"Rn{i} hub n{i} 1k", "hub", f"n{i}", 1e-3),
            (f"Rg{i} n{i} 0 1k", f"n{i}", "0", 1e-3),
        ]
    if add_loop:
        branches += [("Rloop n1 n2 1k", "n1", "n2", 1e-3)]
    names = ["hub", "leaf", *(f"n{i}" for i in range(1, leaves + 1))]
    indices = {name: index for index, name in enumerate(names)}
    fixed = {"in": 1.0 + 0j, "0": 0j}
    row, col, data = [], [], []
    rhs = np.zeros(len(names), dtype=complex)
    for _, left, right, y in branches:
        for x, other in ((left, right), (right, left)):
            if x in indices:
                i = indices[x]
                row.append(i)
                col.append(i)
                data.append(y)
                if other in indices:
                    row.append(i)
                    col.append(indices[other])
                    data.append(-y)
                else:
                    rhs[i] += y * fixed[other]
    matrix = sp.coo_matrix((data, (row, col)), shape=(len(names), len(names))).tocsc()
    lu = splu(matrix)
    sparse = lu.solve(rhs)
    a = 1.0 / (omega * inductance)
    b = omega * capacitance
    g = 1.0 + leaves / 2_000.0
    hub = a / complex(a, (b - a) * g / b)
    leaf = hub * complex(1.0, -g / b)
    expected = np.array([hub, leaf, *([hub / 2] * leaves)])
    deck = "V1 in 0 AC 1\n" + "\n".join(line for line, *_ in branches) + "\n"
    return names, branches, fixed, matrix, rhs, sparse, expected, deck


def physical_kcl(names, branches, fixed, voltages):
    values = {**fixed, **dict(zip(names, voltages))}
    currents = {name: 0j for name in names}
    for _, left, right, y in branches:
        amp = y * (values[left] - values[right])
        if left in currents:
            currents[left] += amp
        if right in currents:
            currents[right] -= amp
    return max(abs(amp) for amp in currents.values())


def relative(actual, expected):
    return float(np.max(np.abs(actual - expected) / np.maximum(np.abs(expected), 1e-15)))


def run(solver):
    results = []
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "case.cir"
        for case in cases():
            hz, _, _, cap, leaves, leaf_first, add_loop = case
            names, branches, fixed, matrix, rhs, sparse, expected, deck = prepare(case)
            oracle_error = relative(sparse, expected)
            oracle_kcl = physical_kcl(names, branches, fixed, sparse)
            assert oracle_error < 2e-12, (case, oracle_error)
            assert oracle_kcl < 1e-12, (case, oracle_kcl)
            result = dict(
                frequency_hz=hz,
                capacitance=cap,
                free_nodes=len(names),
                leaf_first=leaf_first,
                loop=add_loop,
                sparse_nnz=matrix.nnz,
                sparse_analytic_relative_error=oracle_error,
                sparse_matrix_kcl_a=float(np.max(np.abs(matrix @ sparse - rhs))),
                sparse_branch_kcl_a=float(oracle_kcl),
            )
            if solver:
                path.write_text(deck, encoding="utf-8")
                process = subprocess.run(
                    [solver, str(path), str(hz)], check=True, text=True, capture_output=True,
                )
                csv_rows = csv.DictReader(io.StringIO(process.stdout))
                actual = {
                    row["node"]: complex(float(row["real_V"]), float(row["imag_V"]))
                    for row in csv_rows
                }
                # Also verify that original prescribed voltages are preserved.
                for name, volts in fixed.items():
                    assert abs(actual[name] - volts) < 1e-15, (case, name, actual[name])
                values = np.array([actual[name] for name in names])
                actual_error = relative(values, sparse)
                actual_kcl = physical_kcl(names, branches, fixed, values)
                assert actual_error < 2e-12, (case, actual_error)
                assert actual_kcl < 1e-12, (case, actual_kcl)
                result.update(
                    electra_sparse_relative_error=actual_error,
                    electra_branch_kcl_a=float(actual_kcl),
                )
            results.append(result)
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--solver", help="Path to release electra-ac-solve binary")
    args = parser.parse_args()
    results = run(args.solver)
    error_keys = [key for key in results[0] if "error" in key or "kcl_a" in key]
    print(json.dumps({
        "solver_compared": bool(args.solver),
        "cases": len(results),
        "maxima": {key: max(result[key] for result in results) for key in error_keys},
        "results": results,
    }, indent=2))
