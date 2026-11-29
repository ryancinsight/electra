"""Verify the routed synchronous-buck board and its manufacturing readback."""

import argparse
from dataclasses import asdict
import csv
import math
import shutil
import json
from pathlib import Path
import subprocess

import pcbnew

from electra_pcb.desktop_workflow import drc_report
from electra_pcb.fabricator import export


REQUIRED = {
    "VIN": {"J1.1", "Q1.1"},
    "SW": {"Q1.2", "L1.1"},
    "VOUT": {"L1.2", "C1.1", "R1.1", "J2.1"},
    "GND": {"Q1.4", "J1.2", "C1.2", "R1.2", "J2.2"},
    "PWM": {"Q1.3", "J3.1"},
}


def _coordinates(board):
    pads = {}
    for footprint in board.GetFootprints():
        for pad in footprint.Pads():
            if pad.GetNetname():
                pads.setdefault(pad.GetNetname(), []).append(
                    (f"{footprint.GetReference()}.{pad.GetNumber()}", tuple(pad.GetPosition()))
                )
    return pads


def _connected(board, net, pads):
    points = {point for _, point in pads}
    edges = []
    for item in board.GetTracks():
        if item.GetNetname() == net:
            edges.append((tuple(item.GetStart()), tuple(item.GetEnd())))
    seen = {next(iter(points))}
    changed = True
    while changed:
        changed = False
        for start, end in edges:
            if start in seen and end not in seen:
                seen.add(end)
                changed = True
            elif end in seen and start not in seen:
                seen.add(start)
                changed = True
    return points <= seen


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("solver", "fabrication-reader", "kicad-cli", "output"):
        parser.add_argument("--" + name, required=True, type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    root = Path(__file__).resolve().parents[2]
    inputs = (root / "integrations/kicad-board/fixtures/buck.kicad_pcb",
              root / "examples/power/buck.cir", root / "examples/power/buck-phase.csv",
              root / "docs/board/buck.md")
    for path in inputs:
        shutil.copyfile(path, args.output / path.name)
    board_path = args.output / inputs[0].name
    board = pcbnew.LoadBoard(str(board_path))
    pads = _coordinates(board)
    observed = {net: {name for name, _ in values} for net, values in pads.items()}
    if observed != REQUIRED or any(not _connected(board, net, values) for net, values in pads.items()):
        raise ValueError(f"switching-module connections differ: {observed}")
    values = {part.GetReference(): part.GetValue() for part in board.GetFootprints()}
    required = {"L1": "100uH", "C1": "10uF", "R1": "5R", "Q1": "IDEAL_HALF_BRIDGE",
                "J1": "SUPPLY_5V", "J2": "LOAD_PORT", "J3": "PWM_40_PERCENT"}
    if values != required:
        raise ValueError(f"assembled buck components differ: {values}")
    deck = (args.output / "buck.cir").read_text().split(".control")[0].splitlines()[1:]
    cards = [line.split() for line in deck if line.strip() and not line.startswith("*")]
    expected_cards = ["Vsw sw 0 PULSE(0 5 0 1n 1n 39.999u 100u)", "L1 sw out 100u IC=0",
                      "C1 out 0 10u IC=0", "R1 out 0 5", ".temp 27", ".options reltol=1e-8 abstol=1e-14",
                      ".tran 0.1u 0.002 0 0.1u UIC"]
    if sorted(cards) != sorted(row.split() for row in expected_cards):
        raise ValueError("buck deck differs from the selected ngspice reference")

    run = subprocess.run([str(args.solver)], check=True, capture_output=True, text=True, timeout=30)
    (args.output / "phase-trace.csv").write_text(run.stdout, encoding="utf8")
    (args.output / "startup-summary.txt").write_text(run.stderr, encoding="utf8")
    observations = list(csv.DictReader(run.stdout.splitlines()))
    with (args.output / "buck-phase.csv").open(newline="") as source:
        reference = list(csv.DictReader(source))
    if len(observations) != 40 or len(reference) != 40:
        raise ValueError("expected one sample inside each high and low interval of 20 cycles")
    worst = {}
    for pos, (measured, expected) in enumerate(zip(observations, reference)):
        high = pos % 2 == 0
        tick = pos // 2 * 1000 + (200 if high else 700)
        if (int(measured["step"]) != tick or measured["phase"] != ("high" if high else "low")
                or round(float(expected["time_s"]) / 1e-7) != tick
                or float(expected["pole_V"]) != (5. if high else 0.)):
            raise ValueError(f"reference and solver phases differ at sample {pos}")
        volts = float(expected["out_V"])
        refs = {"voltage_v": volts, "inductor_current_a": float(expected["inductor_A"]),
                "load_current_a": volts / 5., "load_power_w": volts * volts / 5.,
                "source_power_w": -float(expected["pole_V"]) * float(expected["pole_source_A"])}
        for field, value in refs.items():
            actual = float(measured[field])
            if not math.isclose(actual, value, rel_tol=0.02):
                raise ValueError(f"{tick} {field}: {actual} differs from ngspice {value}")
            error = abs(actual / value - 1.) if value else 0.
            worst[field] = max(worst.get(field, 0.), error)
    drc = drc_report(board_path, args.kicad_cli)
    summary = export(board_path, args.output / "manufacturing",
                     kicad_cli=args.kicad_cli, reader=args.fabrication_reader)
    if (summary.layers, summary.pads, summary.plated_holes, summary.non_plated_holes,
        summary.bom_designators, summary.placements) != (("F.Cu", "B.Cu"), 15, 0, 0, 7, 7):
        raise ValueError(f"switching-supply manufacturing readback differs: {summary}")
    result = {"terminals": {key: sorted(val) for key, val in observed.items()},
              "readback": asdict(summary), "drc": drc, "max_relative_errors": worst}
    (args.output / "board.json").write_text(json.dumps(result, indent=2), encoding="utf8")


if __name__ == "__main__":
    main()
