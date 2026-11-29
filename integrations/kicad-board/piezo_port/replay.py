"""Replay the passive piezo port against a series/parallel electrical reference."""
import argparse
import cmath
import csv
from dataclasses import asdict
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys

import pcbnew

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from electra_pcb.desktop_workflow import drc_report
from electra_pcb.fabricator import export


def copper_terminals(board_path, deck):
    cards = {line.split()[0]: line.split()[1:] for line in deck.read_text().splitlines()
             if line and line[0] not in "*."}
    expected = {"J1": cards["V1"][:2], "R1": cards["R1"][:2], "PZ1": cards["C0"][:2]}
    board = pcbnew.LoadBoard(str(board_path))
    actual = {part.GetReference(): {pad.GetNumber(): pad.GetNetname() for pad in part.Pads()}
              for part in board.GetFootprints()}
    wanted = {ref: dict(zip(("1", "2"), nodes, strict=True)) for ref, nodes in expected.items()}
    if actual != wanted or board.FindFootprintByReference("R1").GetValue() != cards["R1"][2] + "R":
        raise ValueError(f"deck and assembled board differ: {actual}, expected {wanted}")
    return actual


def trace(binary, deck, hz):
    # Source conventions: one volt RMS and passive-sign branch currents.
    omega = math.tau * hz
    zm = 8 + 1j * (omega * 250e-6 - 1 / (omega * 100e-12))
    port = 1 / (1 + 47 * (1 / zm + 1j * omega * 1e-9))
    im = port / zm
    source = (1 - port) / 47
    reference = {"port_V": port, "series_A": source, "motional_A": im,
                 "shunt_A": 1j * omega * 1e-9 * port,
                 "load_W": abs(im)**2 * 8, "series_W": abs(source)**2 * 47,
                 "delivered_W": source.real}
    solved = subprocess.run([str(binary), str(deck), str(hz)], capture_output=True, text=True,
                            check=True, timeout=30)
    volts = {r["node"]: complex(float(r["real_V"]), float(r["imag_V"]))
             for r in csv.DictReader(solved.stdout.splitlines())}
    if set(volts) != {"0", "drive", "piezo", "m", "n"} or volts["0"] != 0 or volts["drive"] != 1:
        raise ValueError(f"AC source or node identities differ: {volts}")
    measured_port = volts["piezo"]
    series = (volts["drive"] - measured_port) / 47
    motional = (measured_port - volts["m"]) / 8
    observed = {"port_V": measured_port, "series_A": series, "motional_A": motional,
                "shunt_A": 1j * omega * 1e-9 * measured_port,
                "load_W": abs(motional)**2 * 8, "series_W": abs(series)**2 * 47,
                "delivered_W": (volts["drive"] * series.conjugate()).real}
    # Each phasor and power must meet the inherited 0.1% AC response budget.
    for field, expected in reference.items():
        if not cmath.isclose(observed[field], expected, rel_tol=0.001):
            raise ValueError(f"{hz:g} Hz {field}: {observed[field]} differs from {expected}")
    # Also check the currents on the other two devices in the motional branch.
    il = (volts["m"] - volts["n"]) / (1j * omega * 250e-6)
    ic = 1j * omega * 100e-12 * volts["n"]
    for current in (il, ic, series - observed["shunt_A"]):
        if not cmath.isclose(current, im, rel_tol=0.001):
            raise ValueError(f"{hz:g} Hz motional branch current {current} differs from {im}")
    return reference, observed, solved


def replay(args):
    args.output.mkdir(parents=True, exist_ok=False)
    board = args.output / "port.kicad_pcb"
    deck = args.output / "port.cir"
    for target in (board, deck, args.output / "README.md"):
        shutil.copyfile(HERE / target.name, target)
    report = {"terminals": copper_terminals(board, deck)}
    report["drc"] = drc_report(board, args.kicad_cli)
    package = export(board, args.output / "manufacturing", kicad_cli=args.kicad_cli,
                     reader=args.fabrication_reader)
    if (package.layers, package.pads, package.plated_holes, package.non_plated_holes,
        package.bom_designators, package.placements) != (("F.Cu", "B.Cu"), 10, 4, 0, 3, 3):
        raise ValueError(f"unexpected fabrication readback {package}")
    report["readback"] = asdict(package)
    fs = 1 / (math.tau * math.sqrt(250e-6 * 100e-12))
    with (args.output / "trace.csv").open("w", newline="", encoding="utf8") as output:
        writer = csv.writer(output)
        writer.writerow(["Hz", "quantity", "reference_real", "reference_imag", "solver_real", "solver_imag"])
        for index, hz in enumerate((0.9e6, 1e6, fs, fs * math.sqrt(1 + 100e-12 / 1e-9), 1.1e6)):
            reference, observed, solved = trace(args.solver, deck, hz)
            (args.output / f"node-volts-{index}.csv").write_text(solved.stdout, encoding="utf8")
            (args.output / f"residual-{index}.txt").write_text(solved.stderr, encoding="utf8")
            for name, expected in reference.items():
                value = observed[name]
                writer.writerow([hz, name, expected.real, expected.imag, value.real, value.imag])
    (args.output / "board.json").write_text(json.dumps(report, indent=2), encoding="utf8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("solver", "kicad-cli", "fabrication-reader", "output"):
        parser.add_argument("--" + name, required=True, type=Path)
    replay(parser.parse_args())
