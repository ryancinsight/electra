"""Read a KiCad STEP assembly and emit its located facets for electra-mechanical."""
import argparse
from collections import defaultdict
from pathlib import Path
import re
from urllib.parse import quote

from OCP.Bnd import Bnd_Box
from OCP.BRep import BRep_Tool
from OCP.BRepBndLib import BRepBndLib
from OCP.BRepMesh import BRepMesh_IncrementalMesh
from OCP.collections import Sequence_TDF_Label, Sequence_TCollection_AsciiString
from OCP.IFSelect import IFSelect_RetDone
from OCP.STEPCAFControl import STEPCAFControl_Reader
from OCP.TCollection import TCollection_ExtendedString
from OCP.TDataStd import TDataStd_Name
from OCP.TDF import TDF_Label
from OCP.TDocStd import TDocStd_Document
from OCP.TopAbs import TopAbs_FACE, TopAbs_SOLID, TopAbs_REVERSED
from OCP.TopExp import TopExp_Explorer
from OCP.TopLoc import TopLoc_Location
from OCP.TopoDS import TopoDS
from OCP.XCAFDoc import XCAFDoc_DocumentTool


def subshapes(shape, kind):
    explorer = TopExp_Explorer(shape, kind)
    while explorer.More():
        yield explorer.Current()
        explorer.Next()


def bounds(shape):
    box = Bnd_Box()
    BRepBndLib.AddOptimal_s(shape, box, False, False)
    return box.CornerMin().Coord(), box.CornerMax().Coord()


def name(label):
    attr = TDataStd_Name()
    return attr.Get().ToExtString() if label.FindAttribute(TDataStd_Name.GetID_s(), attr) else ""


def read(path):
    document = TDocStd_Document(TCollection_ExtendedString("MDTV-XCAF"))
    reader = STEPCAFControl_Reader()
    reader.SetNameMode(True)
    if reader.ReadFile(str(path)) != IFSelect_RetDone or not reader.Transfer(document):
        raise ValueError("STEP assembly transfer failed")
    units = Sequence_TCollection_AsciiString()
    reader.Reader().FileUnits(units, Sequence_TCollection_AsciiString(), Sequence_TCollection_AsciiString())
    lengths = {entry.ToCString().lower() for entry in units}
    if lengths != {"millimetre"}:
        raise ValueError(f"expected millimetre STEP length units, found {lengths}")

    tool = XCAFDoc_DocumentTool.ShapeTool_s(document.Main())
    roots = Sequence_TDF_Label()
    tool.GetFreeShapes(roots)
    bodies = defaultdict(list)
    pending = [(label, TopLoc_Location(), ()) for label in roots]
    while pending:
        label, location, occurrences = pending.pop()
        referred = TDF_Label()
        if tool.GetReferredShape_s(label, referred):
            pending.append((referred, location.Multiplied(tool.GetLocation_s(label)),
                            (*occurrences, name(label))))
            continue
        children = Sequence_TDF_Label()
        if tool.GetComponents_s(label, children):
            pending.extend((c, location, occurrences) for c in children)
            continue
        product = name(label)
        clean_path = [part for part in occurrences if part and not part.startswith("=>")]
        if clean_path:
            path_name = "/".join(quote(part, safe="") for part in clean_path)
            key = ("connector_" if re.fullmatch(r"J[0-9]+", path_name) else "part_") + path_name
        elif product.endswith("_PCB"):
            key = "board"
        else:
            key = "solid_" + quote(product, safe="")
        copper = product.endswith("_copper") and not clean_path
        if not copper and key in bodies:
            raise ValueError(f"ambiguous STEP solid group {key}")
        for solid in subshapes(tool.GetShape_s(label).Moved(location), TopAbs_SOLID):
            # KiCad groups copper into one compound. Preserve each occupied
            # elevation without inferring missing layers or their electrical nets.
            group = f"copper_z{bounds(solid)[0][2]:.6f}" if copper else key
            bodies[group].append(solid)
    if not bodies:
        raise ValueError("STEP has no located solids")
    return dict(bodies)


def triangles(solid):
    # Deflection affects the display tessellation only. Qualification reads B-rep vertices.
    mesh = BRepMesh_IncrementalMesh(solid, 0.025, False, 0.1, False)
    if not mesh.IsDone():
        raise ValueError("OpenCASCADE could not tessellate a solid")
    for surface in subshapes(solid, TopAbs_FACE):
        face = TopoDS.Face(surface)
        location = TopLoc_Location()
        triangulation = BRep_Tool.Triangulation_s(face, location)
        if triangulation is None:
            raise ValueError("missing surface triangulation")
        for i in range(1, triangulation.NbTriangles() + 1):
            a, b, c = triangulation.Triangle(i).Get()
            indices = (a, c, b) if face.Orientation() == TopAbs_REVERSED else (a, b, c)
            yield [v for n in indices for v in triangulation.Node(n).Transformed(location.Transformation()).Coord()]


def write_mesh(bodies, stream):
    stream.write("mesh mm 1\n")
    for group, solids in sorted(bodies.items()):
        stream.write(f"body {group}\n")
        for solid in solids:
            for facet in triangles(solid):
                stream.write("tri " + " ".join(format(v, ".15g") for v in facet) + "\n")
        stream.write("end\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("step", type=Path)
    parser.add_argument("mesh", type=Path)
    args = parser.parse_args()
    bodies = read(args.step)
    with args.mesh.open("x", encoding="ascii") as out:
        write_mesh(bodies, out)
