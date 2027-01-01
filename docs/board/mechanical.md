# Mechanical assembly readback

Electra owns the facet grammar, named bodies, millimetre coordinates and display.
Gaia owns the exact orientation test. A triangle is collinear if and only if
all three coordinate-plane determinants vanish, since they are the three
components of the cross product. Pass the original finite coordinates to
Gaia so no preliminary subtraction can overflow or erase a small difference.
Gaia uses integer arithmetic outside its expansion range, which can allocate.

A valid record has at most ten fields. The parser retains at most eleven
borrowed tokens to detect excess input before parsing numbers. It borrows
names from the source during duplicate checks and owns each output name once.

Build `cargo build --locked -p electra-board --bin electra-step`. With KiCad 9 on PATH,
run `electra-step BOARD.kicad_pcb ASSEMBLY.step` to export the saved board, routed copper,
pads, zones, holes and resolved component models at PCB origin (0, 0). Use a new output
path. KiCad prints model resolution diagnostics during export.

The independent reader uses OpenCASCADE through `cadquery-ocp-novtk==8.0.1.1.0`.
In that Python environment, run the following with the Python interpreter that provides
KiCad 9 pcbnew and absolute paths to the exporter and presenter.

```text
python integrations/kicad-board/mechanical/qualify.py KICAD_PYTHON ELECTRA_STEP ELECTRA_MECHANICAL
```

The coupon has a 40 × 27 mm outline with a 10 × 9 mm notch. Four 35 µm copper foils
surround three cores of 0.40, 0.66 and 0.40 mm. The reader measures exact B-rep vertices and
substrate volume before any display tessellation. It verifies millimetres, the reversal
of PCB Y in the STEP frame and four track positions at their expected elevations.
The two keyed connectors have a 5 mm directed datum edge and a 2.5 mm body height.

| Connector | Reimported mounting datum XYZ (mm) | Directed edge angle | Outer face Z (mm) |
| --- | --- | ---: | ---: |
| J1, front | 10.000, −9.000, 2.115 | +29.000° | 4.615 |
| J2, back | 25.000, −15.000, −0.835 | −17.000° | −3.335 |

The drawing acceptance ticks are 0.001 mm and 0.001°. The fixture checks all ten vertices
of each connector and rejects displacements or rotations of two ticks. KiCad 9.0.2 adds
0.05 mm above the outer copper to each model's specified mounting offset. The reader
checks the bottom-side flip as well as the rotations. The test also rejects an occupied
export path and verifies that its contents survive. [KiCad 9.0.2 placement convention](https://github.com/KiCad/kicad-source-mirror/blob/9.0.2/pcbnew/exporters/step/step_pcb_model.cpp#L2807-L2868)


## Inspect the exported board

Build the presenter with `cargo +1.97.0 build --locked --manifest-path integrations/metis-probe/Cargo.toml --bin electra-mechanical`.
The CAD reader recovers assembly occurrences and applies their cumulative placements
before tessellating surfaces. The copper group names contain the actual lower Z in mm.
STEP does not encode the original electrical nets in these group names.

```text
python integrations/kicad-board/mechanical/readback.py ASSEMBLY.step ASSEMBLY.mesh
electra-mechanical ASSEMBLY.mesh PREVIEW.ppm
```

The first command needs the independent OpenCASCADE environment. The second creates a
binary PPM image from the imported facets using the Metis framebuffer and Iris render
interface. The top view preserves the notch and underside occlusion. The oblique copper-only
view shows all four tracks at their true elevations. The reference mesh has seven groups,
2,084 triangles and overall extents of 40.000 × 27.000 × 7.950 mm.

Use `--output NEW_DIRECTORY` on the qualification command to retain the source
board, keyed model, exported STEP, mesh and preview together.
