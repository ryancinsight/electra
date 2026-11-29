"""Verify the routed synchronous-buck board and its manufacturing readback."""

import argparse
import json
from pathlib import Path
import subprocess

import pcbnew

from electra_pcb.fabricator import export


REQUIRED = {
    "VIN": {"J1.1", "Q1.1"},
    "SW": {"Q1.2", "L1.1"},
    "VOUT": {"L1.2", "C1.1", "R1.1", "J2.1"},
    "GND": {"J1.2", "C1.2", "R1.2", "J2.2"},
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
    parser = argparse.ArgumentParser()
    parser.add_argument("board", type=Path)
    parser.add_argument("--kicad-cli", default="kicad-cli")
    parser.add_argument("--reader", default="electra-fabrication")
    parser.add_argument("--trace", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    board = pcbnew.LoadBoard(str(args.board))
    pads = _coordinates(board)
    observed = {net: {name for name, _ in values} for net, values in pads.items()}
    if observed != REQUIRED:
        raise SystemExit(f"pad/net mismatch: {observed!r}")
    for net, values in pads.items():
        if not _connected(board, net, values):
            raise SystemExit(f"disconnected net: {net}")

    args.output.mkdir(parents=True, exist_ok=False)
    drc_report = args.output / "drc.json"
    subprocess.run(
        [
            args.kicad_cli,
            "pcb",
            "drc",
            "--format",
            "json",
            "--severity-error",
            "--all-track-errors",
            "-o",
            str(drc_report),
            str(args.board),
        ],
        check=True,
    )
    drc = json.loads(drc_report.read_text(encoding="utf-8"))
    errors = drc["violations"] + drc["unconnected_items"]
    if errors:
        raise SystemExit(f"KiCad DRC errors: {errors!r}")
    trace = subprocess.run([str(args.trace)], check=True, capture_output=True, text=True)
    trace_rows = [line for line in trace.stdout.splitlines() if line and line[0].isdigit()]
    if not trace_rows or not any(",high," in line for line in trace_rows) or not any(",low," in line for line in trace_rows):
        raise SystemExit("buck trace did not contain both PWM phases")
    package = args.output / "fabrication"
    summary = export(args.board, package, kicad_cli=args.kicad_cli, reader=args.reader)
    (args.output / "provenance.json").write_text(
        json.dumps(
            {
                "board": str(args.board),
                "deck": "examples/power/buck.cir",
                "model": "electra_circuit::transient::power::SynchronousBuck",
                "summary": {
                    "grid_nm": summary.grid_nm,
                    "layers": list(summary.layers),
                    "pads": summary.pads,
                    "plated_holes": summary.plated_holes,
                    "non_plated_holes": summary.non_plated_holes,
                    "bom_designators": summary.bom_designators,
                    "placements": summary.placements,
                },
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    (args.output / "phase-trace.csv").write_text(trace.stdout, encoding="utf-8")
    print(f"buck board passed: {summary.pads} pads, DRC clean, fabrication readback clean")


if __name__ == "__main__":
    main()
