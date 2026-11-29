"""Replay the saved amplifier coupon against its level-1 deck and ngspice AC trace."""
import argparse
from dataclasses import asdict
import csv
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys

import pcbnew

HERE = Path(__file__).resolve().parent
EXAMPLES = HERE.parents[2] / "examples" / "semiconductor"
sys.path.insert(0, str(HERE.parent))
from electra_pcb.desktop_workflow import drc_report
from electra_pcb.fabricator import export


def verify_board(board, deck):
    # Only the pinned level-1 experiment has the independently generated trace.
    cards = [line.split() for line in deck.read_text().splitlines()[1:] if line.strip()]
    control = cards.index([".control"])
    required = [
        ["VDD", "supply", "0", "5"], ["RD", "supply", "d", "2k"],
        ["VG", "g", "0", "DC", "2", "AC", "1"],
        ["M1", "d", "g", "0", "0", "ideal", "W=10u", "L=1u"],
        ".model ideal NMOS(LEVEL=1 VTO=1 KP=100u LAMBDA=0 GAMMA=0 TNOM=27)".split(),
        [".temp", "27"], [".options", "gmin=1e-22"],
    ]
    if sorted(cards[:control]) != sorted(required) or ["ac", "lin", "3", "100", "10000"] not in cards[control:]:
        raise ValueError("model, bias, or AC sweep differs from the ngspice reference")
    pins = {"GATE": "g", "DRAIN": "d", "GND": "0", "VDD": "supply"}
    saved = pcbnew.LoadBoard(str(board))
    actual = {fp.GetReference(): (fp.GetValue(), {p.GetNumber(): pins[p.GetNetname()] for p in fp.Pads()})
              for fp in saved.GetFootprints()}
    values = {card[0]: card[1:] for card in cards[:control]}
    drain, gate, source, bulk = values["M1"][:4]
    if source != bulk:
        raise ValueError("the fixture requires a source-tied body")
    expected = {"Q1": ("LEVEL1_GDS", {"1": gate, "2": drain, "3": source}),
                "R1": (values["RD"][2], {"1": values["RD"][0], "2": values["RD"][1]}),
                "J1": ("VIN_GATE", {"1": values["VG"][0]}),
                "J2": ("VDD_5V", {"1": values["VDD"][0]}),
                "J3": ("GND", {"1": values["VDD"][1]})}
    if actual != expected:
        raise ValueError(f"saved board differs from the circuit: {actual}")
    return actual


def replay(args):
    args.output.mkdir(parents=True, exist_ok=False)
    board = args.output / "amplifier.kicad_pcb"
    deck = args.output / "nmos-gain.cir"
    reference = args.output / "nmos-gain.dat"
    for target in (deck, reference):
        shutil.copyfile(EXAMPLES / target.name, target)
    for target in (board, args.output / "README.md"):
        shutil.copyfile(HERE / target.name, target)
    terminals = verify_board(board, deck)
    drc = drc_report(board, args.kicad_cli)
    package = export(board, args.output / "manufacturing", kicad_cli=args.kicad_cli,
                     reader=args.fabrication_reader)
    if (package.layers, package.pads, package.plated_holes, package.non_plated_holes,
        package.bom_designators, package.placements) != (("F.Cu", "B.Cu"), 8, 0, 0, 5, 5):
        raise ValueError(f"unexpected amplifier fabrication readback: {package}")

    # Model at 27 °C: beta = 100 µA/V² × (10 µm / 1 µm).
    result = subprocess.run([str(args.solver), "5", "2", "2000", "1", "0.001"],
                            check=True, capture_output=True, text=True, timeout=30)
    (args.output / "bias.csv").write_text(result.stdout, encoding="utf8")
    row, = csv.DictReader(result.stdout.splitlines())
    # Saturation law Id=beta*(Vg-Vt)^2/2, Vd=Vdd-Rd*Id, P=V*I.
    bias_reference = dict(drain_V=4., drain_A=0.0005, supply_A=-0.0005,
                          supply_delivered_W=0.0025, load_W=0.0005, device_W=0.002)
    for field, expected in bias_reference.items():
        if not math.isclose(float(row[field]), expected, rel_tol=0.01):
            raise ValueError(f"{field} exceeds the published transistor response budget: {row[field]}")
    observed_gain = float(row["gain_V_per_V"])
    rows = [tuple(map(float, line.split())) for line in reference.read_text().splitlines()]
    if [hz for hz, _, _ in rows] != [100., 5050., 10000.]:
        raise ValueError(f"unexpected reference sweep: {rows}")
    with (args.output / "gain.csv").open("w", newline="", encoding="utf8") as output:
        writer = csv.writer(output)
        writer.writerow(["Hz", "ngspice_real", "ngspice_imag", "electra_real", "electra_imag"])
        for hz, real, imag in rows:
            if imag != 0 or not math.isclose(observed_gain, real, rel_tol=0.01):
                raise ValueError(f"{hz} Hz gain differs: {observed_gain} and {complex(real, imag)}")
            writer.writerow([hz, real, imag, observed_gain, 0])
    report = {"terminals": terminals, "drc": drc, "readback": asdict(package), "bias_reference": bias_reference}
    (args.output / "board.json").write_text(json.dumps(report, indent=2), encoding="utf8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("solver", "fabrication-reader", "kicad-cli", "output"):
        parser.add_argument("--" + name, required=True, type=Path)
    replay(parser.parse_args())
