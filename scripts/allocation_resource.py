"""Collect exact process-tree allocation traffic with Valgrind DHAT."""

from __future__ import annotations

import argparse
import json
import subprocess
from pathlib import Path


ALLOCATION_CEILINGS = {
    "linear": {"allocations": 32_768, "allocated_bytes": 16_777_216},
    "nonlinear": {"allocations": 1_024, "allocated_bytes": 2_097_152},
    "board": {"allocations": 16_777_216, "allocated_bytes": 4_294_967_296},
}


def enforce_allocation_ceilings(totals: dict[str, dict[str, int]]) -> None:
    """Reject allocation traffic above the predeclared per-workload capacities."""
    if set(totals) != set(ALLOCATION_CEILINGS):
        raise RuntimeError("allocation totals must name linear, nonlinear, and board")
    for workload, ceilings in ALLOCATION_CEILINGS.items():
        for metric, ceiling in ceilings.items():
            observed = totals[workload][metric]
            if observed > ceiling:
                raise RuntimeError(
                    f"{workload} {metric} observed {observed}; ceiling {ceiling}"
                )


def write_allocation_totals(output: Path, totals: dict[str, dict[str, int]]) -> None:
    """Persist exact observations before applying the capacity gate."""
    output.write_text(json.dumps(totals, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    enforce_allocation_ceilings(totals)


def parse_expected_processes(values: list[str]) -> dict[str, int]:
    """Parse pinned workload process counts."""
    expected = {}
    for value in values:
        name, separator, count = value.partition("=")
        if not separator or name not in {"linear", "nonlinear", "board"}:
            raise ValueError(f"invalid expected process count: {value!r}")
        expected[name] = int(count)
        if expected[name] <= 0:
            raise ValueError(f"expected process count must be positive: {value!r}")
    required = {"linear", "nonlinear", "board"}
    if set(expected) != required:
        raise ValueError("expected process counts must name linear, nonlinear, and board")
    return expected


def parse_dhat_profiles(profiles: list[Path], expected: int | None) -> dict[str, int]:
    """Sum DHAT total bytes and blocks across complete process profiles."""
    if not profiles:
        raise RuntimeError("DHAT produced no process profiles")
    if expected is not None and len(profiles) != expected:
        raise RuntimeError(f"DHAT produced {len(profiles)} process profiles; expected {expected}")
    aggregate = {"allocations": 0, "allocated_bytes": 0, "processes": 0}
    for profile in profiles:
        document = json.loads(profile.read_text(encoding="utf-8"))
        if document.get("dhatFileVersion") != 2 or document.get("mode") != "heap":
            raise RuntimeError(f"unsupported DHAT heap profile: {profile}")
        points = document.get("pps")
        if not isinstance(points, list):
            raise RuntimeError(f"DHAT profile has no program points: {profile}")
        for point in points:
            if not isinstance(point, dict):
                raise RuntimeError(f"malformed DHAT program point: {profile}")
            total_bytes = point.get("tb")
            total_blocks = point.get("tbk")
            if (
                not isinstance(total_bytes, int)
                or isinstance(total_bytes, bool)
                or total_bytes < 0
                or not isinstance(total_blocks, int)
                or isinstance(total_blocks, bool)
                or total_blocks < 0
            ):
                raise RuntimeError(f"malformed DHAT totals: {profile}")
            aggregate["allocated_bytes"] += total_bytes
            aggregate["allocations"] += total_blocks
        aggregate["processes"] += 1
    return aggregate


def _run_profiled(
    command: list[str], environment: dict[str, str], root: Path, output: Path
) -> str:
    """Run one DHAT root and retain application output beside its profiles."""
    result = subprocess.run(
        command,
        cwd=root,
        env=environment,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        check=False,
    )
    output.write_text(result.stdout + result.stderr, encoding="utf-8")
    if result.returncode != 0:
        raise RuntimeError(f"DHAT command failed with {result.returncode}: {command!r}")
    return result.stdout


def measure_allocations(
    args: argparse.Namespace,
    root: Path,
    commands: dict[str, list[tuple[list[str], object]]],
    environment: dict[str, str],
) -> int:
    """Profile each accepted workload and aggregate its complete process tree."""
    args.output_dir.mkdir(parents=True, exist_ok=False)
    expected_processes = parse_expected_processes(args.expected_processes)
    totals: dict[str, dict[str, int]] = {}
    for name, workload in commands.items():
        start_profiles = set(args.output_dir.glob("*.json"))
        for index, (command, oracle) in enumerate(workload):
            prefix = args.output_dir / f"{name}-{index}"
            measured = [
                args.valgrind,
                "--tool=dhat",
                "--mode=heap",
                "--trace-children=yes",
                f"--dhat-out-file={prefix}-%p.json",
                f"--log-file={prefix}-%p.log",
                *command,
            ]
            output = _run_profiled(measured, environment, root, prefix.with_suffix(".output"))
            oracle(output)
        profiles = sorted(set(args.output_dir.glob("*.json")) - start_profiles)
        totals[name] = parse_dhat_profiles(profiles, expected_processes.get(name))
    write_allocation_totals(args.output, totals)
    print(args.output.read_text(encoding="utf-8"), end="")
    return 0
