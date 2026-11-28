#!/usr/bin/env python3
"""Measure accepted release workloads without including compilation.

``prepare`` pins release artifacts. ``sample`` runs and checks those files,
recording wall time and native process memory. ``derive`` converts calibration
maxima into machine-specific engineering capacities.

Run the complete command through Atlas's bounded runner. The outer runner owns
the process tree and deadline; this script owns workload selection and metrics.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import statistics
import subprocess
import sys
from dataclasses import asdict, dataclass
from pathlib import Path

from allocation_resource import measure_allocations
from process_resource import (
    file_identity,
    machine_identity,
    measure_process,
    positive_count,
    verify_file_identities,
)


ROOT = Path(__file__).resolve().parents[1]
NONLINEAR_TARGETS = ("diode_iv", "transistor_reference", "power_startup")
BOARD_MARKER = "four-layer board, footprint library, cross-highlighting and shared rule 17 passed"
@dataclass(frozen=True)
class Reading:
    """One successful process or process-sequence measurement."""

    elapsed_ns: int
    peak_memory_bytes: int
    return_code: int


def run_checked(command: list[str], *, env: dict[str, str] | None = None) -> str:
    """Run setup work and return UTF-8 output, preserving failure context."""
    result = subprocess.run(
        command,
        cwd=ROOT,
        env=env,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        check=False,
    )
    if result.returncode != 0:
        raise RuntimeError(
            f"command failed with {result.returncode}: {command!r}\n{result.stdout}{result.stderr}"
        )
    return result.stdout


def executable(path: Path) -> str:
    """Return the platform executable path emitted by Cargo."""
    candidate = path.with_suffix(".exe") if os.name == "nt" else path
    if not candidate.is_file():
        raise FileNotFoundError(candidate)
    return str(candidate.resolve())


def nextest_suites(payload: str) -> dict[str, dict[str, object]]:
    """Extract the integration-test suites from nextest's versioned JSON."""
    document = json.loads(payload)
    suites = document.get("rust-suites")
    if not isinstance(suites, dict):
        raise ValueError("nextest JSON has no rust-suites object")
    found: dict[str, dict[str, object]] = {}
    for suite in suites.values():
        if not isinstance(suite, dict):
            continue
        binary_id = suite.get("binary-id")
        path = suite.get("binary-path")
        testcases = suite.get("testcases")
        if not isinstance(binary_id, str) or not isinstance(path, str):
            continue
        for target in NONLINEAR_TARGETS:
            if binary_id.endswith(f"::{target}") or binary_id == target:
                if not isinstance(testcases, dict) or not testcases:
                    raise ValueError(f"nextest listed no cases for {target}")
                found[target] = {
                    "path": str(Path(path).resolve()),
                    "cases": sorted(testcases),
                }
    missing = sorted(set(NONLINEAR_TARGETS) - set(found))
    if missing:
        raise ValueError(f"nextest JSON omitted nonlinear targets: {missing}")
    return found


def artifact_paths(manifest: dict[str, object]) -> list[Path]:
    """Return every executable or script whose content defines a workload."""
    nonlinear = manifest["nonlinear"]
    paths = [Path(manifest["linear"][0]), *(Path(nonlinear[name]["path"]) for name in NONLINEAR_TARGETS)]
    paths.extend(Path(path) for path in manifest["board"])
    cli = "kicad-cli.exe" if os.name == "nt" else "kicad-cli"
    paths.append(Path(manifest["kicad_bin"]) / cli)
    return paths


def prepare(args: argparse.Namespace) -> int:
    """Build the immutable release workload set and write its manifest."""
    target = args.target_dir.resolve()
    environment = dict(os.environ, CARGO_TARGET_DIR=str(target))
    common = ["--release", "--locked", "--offline"]
    run_checked(
        ["cargo", "build", *common, "-p", "electra-circuit", "--example", "mna_profile"],
        env=environment,
    )
    run_checked(
        ["cargo", "build", *common, "-p", "electra-board", "-p", "electra-schematic", "--bins"],
        env=environment,
    )
    listing = run_checked(
        [
            "cargo",
            "nextest",
            "list",
            *common,
            "-p",
            "electra-circuit",
            *(part for target_name in NONLINEAR_TARGETS for part in ("--test", target_name)),
            "--message-format",
            "json",
        ],
        env=environment,
    )
    manifest = {
        "schema": 1,
        "revision": run_checked(["git", "rev-parse", "HEAD"]).strip(),
        "target_dir": str(target),
        "linear": [executable(target / "release" / "examples" / "mna_profile"), "10000", "mna"],
        "nonlinear": nextest_suites(listing),
        "board": [
            str(args.kicad_python.resolve()),
            str((ROOT / "integrations" / "kicad-board" / "verify.py").resolve()),
            executable(target / "release" / "electra-pin-table"),
            executable(target / "release" / "electra-pair"),
        ],
        "kicad_bin": str(args.kicad_bin.resolve()),
    }
    manifest["artifacts"] = {
        str(path.resolve()): file_identity(path.resolve()) for path in artifact_paths(manifest)
    }
    args.output.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(args.output.resolve())
    return 0


def assert_linear(output: str) -> None:
    fields = output.strip().split()
    if len(fields) != 5:
        raise ValueError(f"linear fixture emitted unexpected output: {output!r}")
    values = [float(field) for field in fields]
    if not all(math.isfinite(value) for value in values):
        raise ValueError("linear fixture emitted a nonfinite metric")
    prepared_ms, total_ms, iterations, max_current, max_voltage = values
    if not (0 <= prepared_ms <= total_ms and iterations > 0):
        raise ValueError("linear fixture emitted inconsistent timing or iteration metrics")
    if max_current > 1e-10 or max_voltage > 1e-10:
        raise ValueError("linear fixture exceeded its physical residual gate")


def assert_test_binary(output: str, cases: list[str]) -> None:
    match = re.search(r"test result: ok\. ([0-9]+) passed; 0 failed", output)
    if match is None or int(match.group(1)) != len(cases):
        raise ValueError(f"test binary did not run all {len(cases)} cases: {output!r}")


def assert_board(output: str) -> None:
    if BOARD_MARKER not in output:
        raise ValueError(f"board replay omitted its acceptance marker: {output!r}")


def workload_commands(manifest: dict[str, object]) -> dict[str, list[tuple[list[str], object]]]:
    linear = manifest["linear"]
    nonlinear = manifest["nonlinear"]
    board = manifest["board"]
    if not isinstance(linear, list) or not isinstance(nonlinear, dict) or not isinstance(board, list):
        raise ValueError("malformed workload manifest")
    commands: dict[str, list[tuple[list[str], object]]] = {"linear": [(linear, assert_linear)]}
    commands["nonlinear"] = []
    for name in NONLINEAR_TARGETS:
        suite = nonlinear[name]
        if not isinstance(suite, dict) or not isinstance(suite.get("path"), str):
            raise ValueError(f"malformed {name} suite")
        cases = suite.get("cases")
        if not isinstance(cases, list) or not all(isinstance(case, str) for case in cases):
            raise ValueError(f"malformed {name} cases")
        commands["nonlinear"].append(([suite["path"]], lambda text, cases=cases: assert_test_binary(text, cases)))
    commands["board"] = [(board, assert_board)]
    return commands


def run_workload(
    commands: list[tuple[list[str], object]], environment: dict[str, str]
) -> Reading:
    elapsed = 0
    peak = 0
    for command, oracle in commands:
        process = measure_process(command, ROOT, environment)
        stdout = process.stdout.decode("utf-8", errors="replace")
        stderr = process.stderr.decode("utf-8", errors="replace")
        if process.return_code != 0:
            raise RuntimeError(
                f"workload failed with {process.return_code}: {command!r}\n{stdout}{stderr}"
            )
        oracle(stdout)
        elapsed += process.elapsed_ns
        peak = max(peak, process.peak_memory_bytes)
    return Reading(elapsed, peak, 0)


def quantiles(values: list[int]) -> dict[str, int]:
    ordered = sorted(values)
    return {
        "min": ordered[0],
        "median": int(statistics.median(ordered)),
        "max": ordered[-1],
    }


def sample(args: argparse.Namespace) -> int:
    manifest = json.loads(args.manifest.read_text(encoding="utf-8"))
    verify_file_identities(manifest.get("artifacts"), artifact_paths(manifest))
    commands = workload_commands(manifest)
    environment = dict(os.environ)
    environment["CARGO_TARGET_DIR"] = str(manifest["target_dir"])
    kicad_bin = str(manifest["kicad_bin"])
    environment["PATH"] = kicad_bin + os.pathsep + environment.get("PATH", "")
    rows: dict[str, list[dict[str, int]]] = {name: [] for name in commands}
    budgets = None
    if args.budgets is not None:
        budgets = json.loads(args.budgets.read_text(encoding="utf-8"))["workloads"]
    for name, workload in commands.items():
        for _ in range(args.warmups):
            run_workload(workload, environment)
    order = list(commands)
    for repetition in range(args.repetitions):
        rotated = order[repetition % len(order):] + order[:repetition % len(order)]
        for name in rotated:
            reading = run_workload(commands[name], environment)
            if budgets is not None:
                limit = budgets[name]
                if reading.elapsed_ns > limit["elapsed_ns"]:
                    raise RuntimeError(
                        f"{name} elapsed {reading.elapsed_ns} ns exceeds {limit['elapsed_ns']} ns"
                    )
                if reading.peak_memory_bytes > limit["peak_memory_bytes"]:
                    raise RuntimeError(
                        f"{name} peak memory {reading.peak_memory_bytes} B exceeds "
                        f"{limit['peak_memory_bytes']} B"
                    )
            rows[name].append(asdict(reading))
    summary = {}
    for name, samples in rows.items():
        summary[name] = {
            "elapsed_ns": quantiles([row["elapsed_ns"] for row in samples]),
            "peak_memory_bytes": quantiles([row["peak_memory_bytes"] for row in samples]),
            "return_codes": sorted({row["return_code"] for row in samples}),
        }
    result = {
        "schema": 1,
        "phase": args.phase,
        "revision": manifest["revision"],
        "identity": machine_identity(ROOT, manifest),
        "samples": rows,
        "summary": summary,
    }
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2, sort_keys=True))
    return 0


def next_binary_capacity(value: int, quantum: int) -> int:
    """Ceil to whole quanta, then select the next larger binary count."""
    if value < 0 or quantum <= 0:
        raise ValueError("capacity inputs require a nonnegative value and positive quantum")
    units = max(1, (value + quantum - 1) // quantum)
    return (1 << units.bit_length()) * quantum


def derive(args: argparse.Namespace) -> int:
    """Derive predeclared millisecond and mebibyte engineering capacities."""
    calibration = json.loads(args.calibration.read_text(encoding="utf-8"))
    if calibration.get("phase") != "calibration":
        raise ValueError("capacity derivation requires calibration samples")
    rows = calibration["samples"]
    workloads = {}
    for name, samples in rows.items():
        if not samples:
            raise ValueError(f"calibration has no {name} samples")
        workloads[name] = {
            "elapsed_ns": next_binary_capacity(
                max(sample["elapsed_ns"] for sample in samples), 1_000_000
            ),
            "peak_memory_bytes": next_binary_capacity(
                max(sample["peak_memory_bytes"] for sample in samples), 1_048_576
            ),
            "return_code": 0,
        }
    result = {
        "schema": 1,
        "revision": calibration["revision"],
        "derivation": (
            "ceil maxima to 1 ms and 1 MiB quanta, then select the next strictly larger "
            "power-of-two quantum count"
        ),
        "workloads": workloads,
    }
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps(workloads, indent=2, sort_keys=True))
    return 0


def allocations(args: argparse.Namespace) -> int:
    """Count Linux process-tree allocation traffic separately from timing."""
    if os.name == "nt":
        raise RuntimeError("DHAT allocation measurement requires Linux")
    manifest = json.loads(args.manifest.read_text(encoding="utf-8"))
    verify_file_identities(manifest.get("artifacts"), artifact_paths(manifest))
    environment = dict(os.environ)
    environment["CARGO_TARGET_DIR"] = str(manifest["target_dir"])
    environment["PATH"] = str(manifest["kicad_bin"]) + os.pathsep + environment.get("PATH", "")
    return measure_allocations(args, ROOT, workload_commands(manifest), environment)


def parser() -> argparse.ArgumentParser:
    result = argparse.ArgumentParser(description=__doc__)
    modes = result.add_subparsers(dest="mode", required=True)
    build = modes.add_parser("prepare", help="build and pin release artifacts")
    build.add_argument("--target-dir", type=Path, required=True)
    build.add_argument("--kicad-bin", type=Path, required=True)
    build.add_argument("--kicad-python", type=Path, required=True)
    build.add_argument("--output", type=Path, required=True)
    build.set_defaults(handler=prepare)
    measure = modes.add_parser("sample", help="measure accepted uninstrumented workloads")
    measure.add_argument("--manifest", type=Path, required=True)
    measure.add_argument("--phase", choices=("calibration", "holdout"), required=True)
    measure.add_argument("--warmups", type=positive_count, default=1)
    measure.add_argument("--repetitions", type=positive_count, required=True)
    measure.add_argument("--budgets", type=Path)
    measure.add_argument("--output", type=Path, required=True)
    measure.set_defaults(handler=sample)
    capacity = modes.add_parser("derive", help="derive engineering capacities from calibration")
    capacity.add_argument("--calibration", type=Path, required=True)
    capacity.add_argument("--output", type=Path, required=True)
    capacity.set_defaults(handler=derive)
    heap = modes.add_parser("allocations", help="count Linux process-tree heap traffic")
    heap.add_argument("--manifest", type=Path, required=True)
    heap.add_argument("--valgrind", default="valgrind")
    heap.add_argument(
        "--expected-processes",
        action="append",
        default=[],
        metavar="WORKLOAD=COUNT",
    )
    heap.add_argument("--output-dir", type=Path, required=True)
    heap.add_argument("--output", type=Path, required=True)
    heap.set_defaults(handler=allocations)
    return result


def main() -> int:
    args = parser().parse_args()
    try:
        return args.handler(args)
    except (OSError, RuntimeError, ValueError, KeyError, TypeError) as error:
        print(f"resource measurement failed: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
