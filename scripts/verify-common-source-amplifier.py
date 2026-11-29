"""Build and qualify the real common-source amplifier reference board.

The board topology mirrors ``examples/semiconductor/nmos-gain.cir``: Q1 is the
NMOS, R1 is the drain load, R2 is the source return, and J1/J2/J3 expose gate,
drain supply, and ground.  Connectivity is checked from the saved board
objects before DRC and Electra's manufacturing reader are invoked.
"""

import argparse
import json
from pathlib import Path
import shutil
import subprocess
import sys

import pcbnew as k

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "integrations" / "kicad-board"))
from electra_pcb.fabricator import export, snapshot_csv  # noqa: E402

NM = 1_000_000
DECK_PADS = {
    ("Q1", "1"): "GATE", ("Q1", "2"): "DRAIN", ("Q1", "3"): "GND",
    ("R1", "1"): "VDD", ("R1", "2"): "DRAIN",
    ("J1", "1"): "GATE", ("J2", "1"): "VDD", ("J3", "1"): "GND",
}


def point(x, y):
    return k.VECTOR2I(round(x * NM), round(y * NM))


def footprint(board, reference, value, position, pads):
    item = k.FOOTPRINT(board)
    item.SetReference(reference)
    item.SetValue(value)
    item.SetPosition(point(*position))
    for number, offset in pads:
        pad = k.PAD(item)
        pad.SetNumber(number)
        pad.SetShape(k.PAD_SHAPE_RECT if number == "1" else k.PAD_SHAPE_ROUNDRECT)
        pad.SetAttribute(k.PAD_ATTRIB_SMD)
        pad.SetSize(point(1.4, 1.4))
        pad.SetPosition(point(position[0] + offset[0], position[1] + offset[1]))
        layers = k.LSET()
        layers.AddLayer(k.F_Cu)
        pad.SetLayerSet(layers)
        item.Add(pad)
    board.Add(item)
    return item


def make_board(path):
    board = k.BOARD()
    board.SetCopperLayerCount(2)
    nets = {}
    for name in ("GATE", "DRAIN", "VDD", "GND"):
        net = k.NETINFO_ITEM(board, name)
        board.Add(net)
        nets[name] = net

    # Q1: gate, drain, source; the source is directly returned to ground as
    # required by nmos-gain.cir. Resistors and connectors are physical pads.
    parts = {
        "Q1": footprint(board, "Q1", "2N7000", (20, 18), [("1", (-2, 0)), ("2", (0, -2)), ("3", (0, 2))]),
        "R1": footprint(board, "R1", "2k", (29, 16), [("1", (0, -2)), ("2", (0, 2))]),
        "J1": footprint(board, "J1", "VIN_GATE", (12, 18), [("1", (0, 0))]),
        "J2": footprint(board, "J2", "VDD_5V", (36, 14), [("1", (0, 0))]),
        "J3": footprint(board, "J3", "GND", (36, 26), [("1", (0, 0))]),
    }
    assignments = {
        ("Q1", "1"): "GATE", ("Q1", "2"): "DRAIN", ("Q1", "3"): "GND",
        ("R1", "1"): "VDD", ("R1", "2"): "DRAIN",
        ("J1", "1"): "GATE", ("J2", "1"): "VDD", ("J3", "1"): "GND",
    }
    for (reference, number), name in assignments.items():
        pad = next(p for p in parts[reference].Pads() if p.GetNumber() == number)
        pad.SetNet(nets[name])

    def track(name, start, end):
        item = k.PCB_TRACK(board)
        item.SetStart(point(*start))
        item.SetEnd(point(*end))
        item.SetWidth(round(0.35 * NM))
        item.SetLayer(k.F_Cu)
        item.SetNet(nets[name])
        board.Add(item)

    # Every segment terminates at pad centres; this makes the connectivity
    # oracle independent of the schematic and of the DRC implementation.
    track("GATE", (12, 18), (18, 18))
    track("DRAIN", (20, 16), (29, 18))
    track("VDD", (29, 14), (36, 14))
    track("GND", (20, 20), (36, 26))
    edge = k.PCB_SHAPE(board)
    edge.SetShape(k.SHAPE_T_RECT); edge.SetStart(point(8, 10)); edge.SetEnd(point(40, 30))
    edge.SetLayer(k.Edge_Cuts); edge.SetWidth(round(0.05 * NM)); board.Add(edge)
    board.Save(str(path))
    return assignments


def readback(path, assignments):
    board = k.LoadBoard(str(path))
    observed = {}
    for fp in board.GetFootprints():
        for pad in fp.Pads():
            observed[(fp.GetReference(), pad.GetNumber())] = pad.GetNetname()
    expected = dict(DECK_PADS)
    if assignments != expected:
        raise AssertionError({"deck_mapping": expected, "board_mapping": assignments})
    if observed != expected:
        raise AssertionError({"expected": expected, "observed": observed})
    return {"pads": len(observed), "nets": sorted(set(observed.values()))}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--kicad-cli", default="kicad-cli")
    parser.add_argument("--reader", type=Path)
    parser.add_argument("--reference", type=Path, default=ROOT / "examples" / "semiconductor" / "nmos-gain.cir")
    parser.add_argument("--trace", type=Path, default=ROOT / "examples" / "semiconductor" / "nmos-gain.dat")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    reference = args.reference.read_text(encoding="utf-8")
    required = ("RD supply d 2k", "VG g 0 DC 2 AC 1", "M1 d g 0 0 ideal")
    if any(line not in reference for line in required):
        raise AssertionError("reference deck does not match the common-source topology")
    shutil.copy2(args.reference, args.output / "nmos-gain.cir")
    trace_rows = [line.split() for line in args.trace.read_text(encoding="utf-8").splitlines() if line.strip()]
    if len(trace_rows) != 3 or any(len(row) != 3 for row in trace_rows):
        raise AssertionError("reference AC trace must contain three frequency/real/imag rows")
    if any(abs(float(row[1]) + 2.0) > 1e-12 or abs(float(row[2])) > 1e-12 for row in trace_rows):
        raise AssertionError("reference AC trace does not contain the expected common-source gain")
    shutil.copy2(args.trace, args.output / "nmos-gain.dat")
    board_path = args.output / "common-source-amplifier.kicad_pcb"
    assignments = make_board(board_path)
    pad_summary = readback(board_path, assignments)
    drc_path = args.output / "common-source-amplifier-drc.json"
    subprocess.run([args.kicad_cli, "pcb", "drc", "--format", "json", "--severity-error", "-o", str(drc_path), str(board_path)], check=True)
    drc = json.loads(drc_path.read_text(encoding="utf-8"))
    errors = drc["violations"] + drc["unconnected_items"]
    if errors:
        raise AssertionError({"drc_errors": errors})
    result = {"design": "common-source-nmos", "reference_deck": "nmos-gain.cir", "pad_readback": pad_summary, "drc_errors": 0}
    if args.reader is not None:
        package = args.output / "fabrication-package"
        summary = export(board_path, package, kicad_cli=args.kicad_cli, reader=args.reader)
        fabrication = summary.__dict__
        expected = {"grid_nm": 1_000, "layers": ("F.Cu", "B.Cu"), "pads": 8, "plated_holes": 0, "non_plated_holes": 0, "bom_designators": 5, "placements": 5}
        if fabrication != expected:
            raise AssertionError({"expected_fabrication": expected, "observed_fabrication": fabrication})
        result["fabrication"] = fabrication
    result["reference_trace"] = {"rows": len(trace_rows), "gain_real": float(trace_rows[0][1]), "gain_imag": float(trace_rows[0][2])}
    (args.output / "common-source-amplifier-result.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    main()
