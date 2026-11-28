"""Read a KiCad STEP assembly and recover its located solids and length units."""
from collections import defaultdict
import re

from OCP.Bnd import Bnd_Box
from OCP.BRepBndLib import BRepBndLib
from OCP.collections import Sequence_TDF_Label, Sequence_TCollection_AsciiString
from OCP.IFSelect import IFSelect_RetDone
from OCP.STEPCAFControl import STEPCAFControl_Reader
from OCP.TCollection import TCollection_ExtendedString
from OCP.TDataStd import TDataStd_Name
from OCP.TDF import TDF_Label
from OCP.TDocStd import TDocStd_Document
from OCP.TopAbs import TopAbs_SOLID
from OCP.TopExp import TopExp_Explorer
from OCP.TopLoc import TopLoc_Location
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
            path_name = ".".join(clean_path)
            key = ("connector_" if re.fullmatch(r"J[0-9]+", path_name) else "part_") + path_name
        elif product.endswith("_PCB"):
            key = "board"
        else:
            key = product or "solid"
        for solid in subshapes(tool.GetShape_s(label).Moved(location), TopAbs_SOLID):
            # KiCad groups copper into one compound. Preserve each occupied
            # elevation without inferring missing layers or their electrical nets.
            group = f"copper_z{bounds(solid)[0][2]:.6f}" if product.endswith("_copper") else key
            bodies[re.sub(r"[^A-Za-z0-9_.-]", "_", group)].append(solid)
    if not bodies:
        raise ValueError("STEP has no located solids")
    return dict(bodies)
