"""Build the four-layer mechanical reference board with KiCad 9 pcbnew."""
from pathlib import Path
import sys

import pcbnew as k


def point(x_mm, y_mm):
    return k.VECTOR2I(k.FromMM(x_mm), k.FromMM(y_mm))


def write_board(path):
    board = k.BOARD()
    board.SetCopperLayerCount(4)
    # The notch distinguishes the actual outline from its bounding rectangle.
    outline = [(0, 0), (40, 0), (40, 18), (30, 18), (30, 27), (0, 27)]
    for start, end in zip(outline, outline[1:] + outline[:1]):
        edge = k.PCB_SHAPE(board)
        edge.SetShape(k.SHAPE_T_SEGMENT)
        edge.SetStart(point(*start))
        edge.SetEnd(point(*end))
        edge.SetLayer(k.Edge_Cuts)
        edge.SetWidth(k.FromMM(0.05))
        board.Add(edge)
    for row, layer in enumerate((k.F_Cu, k.In1_Cu, k.In2_Cu, k.B_Cu)):
        track = k.PCB_TRACK(board)
        track.SetLayer(layer)
        track.SetStart(point(4, 4 + 4 * row))
        track.SetEnd(point(14 + 2 * row, 4 + 4 * row))
        track.SetWidth(k.FromMM(0.4))
        board.Add(track)
    for designator, x, y, angle, offset, bottom in (
        ("J1", 10, 9, 29, 0.5, False), ("J2", 25, 15, -17, 0.75, True)
    ):
        part = k.FOOTPRINT(board)
        part.SetReference(designator)
        part.SetValue("KeyedConnector")
        part.SetFPID(k.LIB_ID("Electra", "Keyed"))
        part.SetPosition(point(x, y))
        if bottom:
            part.Flip(part.GetPosition(), k.FLIP_DIRECTION_TOP_BOTTOM)
        part.SetOrientationDegrees(angle)
        model = k.FP_3DMODEL()
        model.m_Filename = "${KIPRJMOD}/keyed.step"
        model.m_Offset = k.VECTOR3D(0, 0, offset)
        part.Add3DModel(model)
        board.Add(part)
    if not k.SaveBoard(str(path), board):
        raise RuntimeError("KiCad could not save the mechanical fixture")

    # pcbnew 9 does not expose the stack-up item constructors to Python.
    # Serialize the four foils and three dielectric layers in KiCad's native setup.
    layers = (("F.Cu", "copper", "0.035"), ("dielectric 1", "core", "0.4"),
              ("In1.Cu", "copper", "0.035"), ("dielectric 2", "core", "0.66"),
              ("In2.Cu", "copper", "0.035"), ("dielectric 3", "core", "0.4"),
              ("B.Cu", "copper", "0.035"))
    stack = "(stackup " + " ".join(
        f'(layer "{name}" (type "{kind}") (thickness {depth}))' for name, kind, depth in layers
    ) + ")"
    text = path.read_text(encoding="utf-8")
    if text.count("(setup") != 1:
        raise ValueError("expected one KiCad setup section")
    path.write_text(text.replace("(setup", "(setup " + stack), encoding="utf-8")


if __name__ == "__main__":
    write_board(Path(sys.argv[1]))
