"""Qualify STEP export against a dimensioned four-layer coupon and two keyed connectors."""
import argparse
import math
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from OCP.BRep import BRep_Tool
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
from OCP.TopAbs import TopAbs_VERTEX
from OCP.TopoDS import TopoDS

from connector import write_model
from readback import bounds, read, subshapes, write_mesh

# Acceptance ticks in mechanical drawing units. STEP stores higher precision.
LINEAR_MM = 0.001
ANGULAR_DEG = 0.001


def compare(actual, expected, limit):
    if not math.isfinite(actual) or abs(actual - expected) > limit:
        raise ValueError(f"{actual} outside {expected} ± {limit}")


def check_connector(shape, x, y, mounting_z, angle, side):
    vertices = {BRep_Tool.Pnt_s(TopoDS.Vertex(v)).Coord() for v in subshapes(shape, TopAbs_VERTEX)}
    if len(vertices) != 10:
        raise ValueError(f"keyed prism has {len(vertices)} distinct vertices")
    c, s = math.cos(math.radians(angle)), math.sin(math.radians(angle))
    # Fixture drawing: the 5 mm directed edge and scalene corner resolve orientation.
    profile = [(0, 0), (5, 0), (5, 1), (2, 3), (0, 3)]
    used = []
    for h in (0, 2.5):
        for u, v in profile:
            target = (x + c*u - s*v*side, y + s*u + c*v*side, mounting_z + h*side)
            p = min(vertices, key=lambda point: math.dist(point, target))
            compare(math.dist(p, target), 0, LINEAR_MM)
            used.append(p)
    if len(set(used)) != len(vertices):
        raise ValueError("connector vertex correspondence is not one-to-one")
    a, b = used[:2]
    measured = math.degrees(math.atan2(b[1]-a[1], b[0]-a[0]))
    compare(math.remainder(measured-angle, 360), 0, ANGULAR_DEG)
    return a, measured


def check(bodies):
    copper = sorted((bounds(s) for n, solids in bodies.items() if n.startswith("copper_z")
                     for s in solids), key=lambda pair: pair[0][2])
    if len(bodies) != 7 or len(copper) != 4 or any(len(solids) != 1 for solids in bodies.values()):
        raise ValueError("expected a substrate, four distinct tracks and two connectors")
    # From B to F: 35 µm foils, separated by 0.40, 0.66 and 0.40 mm cores.
    # STEP Y points opposite to PCB Y. Round track ends extend a 0.2 mm radius.
    for (lo, hi), (y, end, z) in zip(copper, [(16, 20, -0.035), (12, 18, 0.40),
                                                (8, 16, 1.095), (4, 14, 1.53)], strict=True):
        for a, e in zip((*lo, *hi), (3.8, -y-0.2, z, end+0.2, -y+0.2, z+0.035), strict=True):
            compare(a, e, LINEAR_MM)
    substrate, = bodies["board"]
    properties = GProp_GProps()
    BRepGProp.VolumeProperties_s(substrate, properties)
    # One linear tick of error on each face bounds swept-volume error by area × tick.
    area = 40*27 - 10*9
    compare(properties.Mass(), area*1.53, (2*area + 2*(40+27)*1.53)*LINEAR_MM)
    for designator, x, y, mount, angle, side in (("J1", 10, -9, 1.565+0.05+0.5, 29, 1),
                                                 ("J2", 25, -15, -0.035-0.05-0.75, -17, -1)):
        shape, = bodies["connector_"+designator]
        p, observed = check_connector(shape, x, y, mount, angle, side)
        print(f"{designator} datum {p[0]:.3f} {p[1]:.3f} {p[2]:.3f} mm, {observed:.3f} degrees")
        for delta, rotation in ((2*LINEAR_MM, 0), (0, 2*ANGULAR_DEG)):
            try:
                check_connector(shape, x+delta, y, mount, angle+rotation, side)
            except ValueError:
                continue
            raise ValueError("out-of-tolerance connector passed")


def qualify(root, pcb_python, exporter, presenter):
    write_model(root/"keyed.step")
    board = root/"board.kicad_pcb"
    subprocess.run([pcb_python, Path(__file__).with_name("board.py"), board], check=True, timeout=60)
    step = root/"board.step"
    subprocess.run([exporter, board, step], check=True, timeout=60)
    before = step.read_bytes()
    repeat = subprocess.run([exporter, board, step], timeout=60)
    if not repeat.returncode or step.read_bytes() != before:
        raise ValueError("export did not preserve the occupied destination")
    bodies = read(step)
    check(bodies)
    mesh, image = root/"assembly.mesh", root/"assembly.ppm"
    with mesh.open("x", encoding="ascii") as out:
        write_mesh(bodies, out)
    subprocess.run([presenter, mesh, image], check=True, timeout=60)
    with image.open("rb") as stream:
        if stream.readline().strip() != b"P6":
            raise ValueError("expected binary PPM")
        width, height = map(int,stream.readline().split())
        if stream.readline().strip() != b"255" or len(stream.read()) != 3*width*height:
            raise ValueError("invalid framebuffer dimensions")
    print(f"reopened {len(bodies)} groups, {len(before)} STEP bytes; preview {width} × {height}")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("pcb_python", type=Path)
    cli.add_argument("exporter", type=Path)
    cli.add_argument("presenter", type=Path)
    cli.add_argument("--output", type=Path, help="retain all outputs in a new directory")
    args = cli.parse_args()
    if args.output:
        args.output.mkdir()
        qualify(args.output, args.pcb_python, args.exporter, args.presenter)
    else:
        with TemporaryDirectory() as tmp:
            qualify(Path(tmp), args.pcb_python, args.exporter, args.presenter)
