"""Export a saved KiCad board through Electra's checked manufacturing path."""

from dataclasses import dataclass
import csv
import io
import os
from pathlib import Path
import shutil
import signal
import subprocess

import pcbnew as k


class FabricationError(RuntimeError):
    """The saved board could not produce a verified manufacturing package."""


@dataclass(frozen=True)
class PackageSummary:
    """Counts and layer identities independently read from an exported package."""

    grid_nm: int
    layers: tuple[str, ...]
    pads: int
    plated_holes: int
    non_plated_holes: int
    bom_designators: int
    placements: int


def export(
    board_path,
    output_dir,
    *,
    kicad_cli="kicad-cli",
    reader="electra-fabrication",
    timeout=300,
):
    """Export and read back one saved board, returning its observed package summary."""
    board_path = Path(board_path)
    output_dir = Path(output_dir)
    if output_dir.exists():
        raise FabricationError(f"output path already exists: {output_dir}")
    board = k.LoadBoard(str(board_path))
    snapshot = snapshot_csv(board)
    command = [str(reader), "export", str(kicad_cli), str(board_path), str(output_dir)]
    options = (
        {"creationflags": subprocess.CREATE_NEW_PROCESS_GROUP}
        if os.name == "nt"
        else {"start_new_session": True}
    )
    try:
        process = subprocess.Popen(
            command,
            text=True,
            stdin=subprocess.PIPE,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            **options,
        )
        stdout, stderr = process.communicate(snapshot, timeout=timeout)
    except subprocess.TimeoutExpired as error:
        _terminate_tree(process)
        _, stderr = process.communicate(timeout=10)
        if output_dir.exists():
            shutil.rmtree(output_dir)
        raise FabricationError(stderr.strip() or str(error)) from error
    except OSError as error:
        raise FabricationError(str(error)) from error
    if process.returncode != 0:
        raise FabricationError(stderr.strip() or f"fabrication reader returned {process.returncode}")
    return _summary(stdout)


def _terminate_tree(process):
    if os.name == "nt":
        subprocess.run(
            ("taskkill", "/PID", str(process.pid), "/T", "/F"),
            check=False,
            capture_output=True,
            timeout=10,
        )
    else:
        os.killpg(process.pid, signal.SIGKILL)


def snapshot_csv(board):
    """Serialize raw board facts without applying manufacturing transforms."""
    output = io.StringIO(newline="")
    rows = csv.writer(output, lineterminator="\n")
    rows.writerow(("grid", round(1_000_000 / k.FromMM(1))))
    stack = list(board.GetEnabledLayers().CuStack())
    layer_names = [board.GetLayerName(layer) for layer in stack]
    for name in layer_names:
        rows.writerow(("layer", name))
    for footprint in board.GetFootprints():
        attributes = footprint.GetAttributes()
        rows.writerow(
            (
                "component",
                footprint.GetReference(),
                footprint.GetValue(),
                str(footprint.GetFPID().GetLibItemName()),
                footprint.GetPosition().x,
                footprint.GetPosition().y,
                round(footprint.GetOrientationDegrees() * 10_000),
                "front" if footprint.GetLayer() == k.F_Cu else "back",
                str(bool(attributes & k.FP_EXCLUDE_FROM_BOM)).lower(),
                str(bool(attributes & k.FP_EXCLUDE_FROM_POS_FILES)).lower(),
                str(bool(attributes & k.FP_DNP)).lower(),
                "board",
            )
        )
        for pad in footprint.Pads():
            drill = tuple(pad.GetDrillSize())
            if pad.GetAttribute() in (k.PAD_ATTRIB_PTH, k.PAD_ATTRIB_NPTH) and max(drill) > 0:
                if drill[0] != drill[1]:
                    raise FabricationError("the Excellon readback currently requires round holes")
                rows.writerow(
                    (
                        "hole",
                        "nonplated" if pad.GetAttribute() == k.PAD_ATTRIB_NPTH else "plated",
                        pad.GetPosition().x,
                        pad.GetPosition().y,
                        drill[0],
                        "board",
                    )
                )
            if pad.GetAttribute() == k.PAD_ATTRIB_NPTH:
                continue
            for layer in pad.GetLayerSet().CuStack():
                if layer in stack:
                    name = board.GetLayerName(layer)
                    row = (name, pad.GetNetname(), pad.GetPosition().x, pad.GetPosition().y)
                    rows.writerow(
                        (
                            "pad",
                            name,
                            footprint.GetReference(),
                            pad.GetNumber(),
                            pad.GetNetname(),
                            pad.GetPosition().x,
                            pad.GetPosition().y,
                            "board",
                        )
                    )
                    rows.writerow(("feature", *row, "board"))
    for item in board.GetTracks():
        if isinstance(item, k.PCB_VIA):
            rows.writerow(
                (
                    "hole",
                    "plated",
                    item.GetPosition().x,
                    item.GetPosition().y,
                    item.GetDrillValue(),
                    "board",
                )
            )
            lower = stack.index(item.TopLayer())
            upper = stack.index(item.BottomLayer())
            for layer in stack[min(lower, upper) : max(lower, upper) + 1]:
                rows.writerow(
                    (
                        "feature",
                        board.GetLayerName(layer),
                        item.GetNetname(),
                        item.GetPosition().x,
                        item.GetPosition().y,
                        "board",
                    )
                )
        else:
            name = item.GetLayerName()
            rows.writerow(
                (
                    "feature",
                    name,
                    item.GetNetname(),
                    item.GetStart().x,
                    item.GetStart().y,
                    "board",
                )
            )
            rows.writerow(
                (
                    "feature",
                    name,
                    item.GetNetname(),
                    item.GetEnd().x,
                    item.GetEnd().y,
                    "board",
                )
            )
    edge_shapes = [
        drawing for drawing in board.GetDrawings() if drawing.GetLayer() == k.Edge_Cuts
    ]
    if len(edge_shapes) == 1 and edge_shapes[0].GetShape() == k.SHAPE_T_RECT:
        start = edge_shapes[0].GetStart()
        end = edge_shapes[0].GetEnd()
        left, right = sorted((start.x, end.x))
        top, bottom = sorted((start.y, end.y))
        edges = (
            (left, top, right, top),
            (right, top, right, bottom),
            (right, bottom, left, bottom),
            (left, bottom, left, top),
        )
    elif edge_shapes and all(shape.GetShape() == k.SHAPE_T_SEGMENT for shape in edge_shapes):
        edges = tuple(
            (shape.GetStart().x, shape.GetStart().y, shape.GetEnd().x, shape.GetEnd().y)
            for shape in edge_shapes
        )
    else:
        raise FabricationError("the fabrication readback requires linear Edge.Cuts segments")
    for edge in edges:
        rows.writerow(("edge", *edge, "board"))
    return output.getvalue()


def _summary(source):
    values = dict(line.split("\t", 1) for line in source.splitlines())
    try:
        return PackageSummary(
            grid_nm=int(values["grid_nm"]),
            layers=tuple(filter(None, values["layers"].split(","))),
            pads=int(values["pads"]),
            plated_holes=int(values["plated_holes"]),
            non_plated_holes=int(values["non_plated_holes"]),
            bom_designators=int(values["bom_designators"]),
            placements=int(values["placements"]),
        )
    except (KeyError, ValueError) as error:
        raise FabricationError("invalid electra-fabrication summary") from error
