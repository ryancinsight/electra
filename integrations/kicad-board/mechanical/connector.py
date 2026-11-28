"""Create the small keyed reference part from its dimensioned local profile."""
import sys
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakePolygon
from OCP.BRepPrimAPI import BRepPrimAPI_MakePrism
from OCP.gp import gp_Pnt, gp_Vec
from OCP.IFSelect import IFSelect_RetDone
from OCP.STEPControl import STEPControl_AsIs, STEPControl_Writer

# The scalene boundary fixes both handedness and angular orientation.
PROFILE = ((0, 0), (5, 0), (5, 1), (2, 3), (0, 3))
HEIGHT_MM = 2.5


def write_model(path):
    wire = BRepBuilderAPI_MakePolygon()
    for x, y in PROFILE:
        wire.Add(gp_Pnt(x, y, 0))
    wire.Close()
    solid = BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(wire.Wire()).Face(),
                                  gp_Vec(0, 0, HEIGHT_MM)).Shape()
    writer = STEPControl_Writer()
    if writer.Transfer(solid, STEPControl_AsIs) != IFSelect_RetDone or writer.Write(str(path)) != IFSelect_RetDone:
        raise RuntimeError("OpenCASCADE could not write the reference connector")


if __name__ == "__main__":
    write_model(sys.argv[1])
