# Fabrication package

Electra exports a saved KiCad board and then reads every manufacturing artifact
back through Rust parsers before accepting the package. The reader does not use
an expected-output manifest. Its comparison input contains raw board facts
extracted through KiCad's Python API.

KiCad exports rounded copper lands as aperture-macro flashes. The X2 reader
retains the net, reference, pad number and flash position, and treats the
percent-delimited aperture geometry as a template. Its comparison covers
those identities and positions. Aperture shape rendering and curved board
outlines are outside the qualified readback. [Gerber aperture macros, §4.5](https://www.ucamco.com/files/downloads/file_en/554/gerber-layer-format-specification-revision-2026-05_en.pdf)

## Export from KiCad's Python interpreter

```python
from electra_pcb.fabricator import export

summary = export(
    "controller.kicad_pcb",
    "controller-fabrication",
    kicad_cli="kicad-cli",
    reader="electra-fabrication",
)
print(summary.layers, summary.plated_holes)
```

The destination must not exist. A failed export removes the destination that
the call created. It never replaces an existing package.

The lower-level Rust command accepts the board snapshot on standard input:

```text
electra-fabrication export <kicad-cli> <board.kicad_pcb> <new-output-dir>
electra-fabrication verify <package-dir>
electra-fabrication inspect <package-dir>
```

`export` and `verify` require snapshot CSV on standard input. `inspect` checks
the package's internal format contracts and reports observed counts without a
source board comparison.

## Package contract

The exporter writes:

- one Gerber X2 file for each enabled copper layer and one for `Edge.Cuts`;
- separate plated and non-plated Excellon drill files;
- an ASCII millimetre/degrees placement file for both board sides;
- `bom.csv`, grouped by exact value and footprint with explicit designators;
- `layer-map.csv`, binding Gerber X2 physical layer indices to KiCad layer
  names and filenames.

The independent readback checks the exact copper-layer order, pad and net
identity, one-to-one hole count and plating, component designators, values,
footprints, positions, rotations, and sides. It also checks the full multiset
of undirected `Edge.Cuts` segments. A different route with the same bounding
box is rejected.

The accepted profile subset is a rectangle or a closed outline composed only
of straight `Edge.Cuts` segments. Arcs, Bézier curves, circles, and polygons
are rejected before export. Round plated and non-plated holes are supported;
slotted holes are rejected rather than approximated.

The Gerber reader takes every command into account or refuses the file:

- An operation without coordinates (`D03*`) acts at the current point, which starts
  at the origin.
- One line can hold several commands. Only an aperture macro (`%AM…*%`) must end its
  line.
- `%TO.N*%`, `%TO.P*%` and `%TD*%` clear the attributes that they name.
- A command after `M02` (or after `M30` in a drill file), a flash inside a region,
  an operation code from 4 to 9, and a negative copper file are errors.
- Net, reference and pad attributes are decoded from their `\uXXXX` escapes. A third
  field of the pad attribute is the pin function and is not compared.

A placement row without a value has an empty value. Rotations compare as directions,
so −90° equals 270°.

## Coordinates and precision

The package uses the saved board's absolute origin. KiCad board coordinates
increase downward in Y; Gerber, Excellon, and placement output use the
opposite Y direction. The comparison applies that declared boundary transform
once.

Gerber export requests format 4.6, so its grid tick is 0.000001 mm (1 nm).
KiCad's ASCII placement writer emits four decimal places in millimetres and
degrees, giving position and angle ticks of 0.0001 mm and 0.0001 degree.
KiCad's metric Excellon writer documents a 0.001 mm coordinate resolution in
decimal mode. The returned `grid_nm` is therefore 1000 nm, the coarsest grid in
the complete package. Comparisons permit at most one tick of the artifact that
owns the value.

These choices follow the
[KiCad 9 command-line export contracts](https://docs.kicad.org/9.0/en/cli/cli.html),
the [Gerber Layer Format Specification, revision 2024.05](https://www.ucamco.com/files/downloads/file_en/456/gerber-layer-format-specification-revision-2024-05_en.pdf),
the [XNC drill format specification, revision 2021.11](https://www.ucamco.com/files/downloads/file_en/452/xnc-format-specification-revision-2021-11_en.pdf),
and KiCad's
[Excellon writer resolution contract](https://gitlab.com/kicad/code/kicad/-/blob/90e17ecabd22e98ff97ba6d63a1aaf78d6d13fa1/pcbnew/exporters/gendrill_Excellon_writer.cpp).

## Replay

`integrations/kicad-board/fabrication_replay.py` exports the committed KiCad 9
fixture with an installed `kicad-cli`. It asserts four copper layers, six
copper pads, four plated holes, one non-plated hole, four BOM designators, and
four placements. It then changes a Gerber net, reroutes the profile while
retaining its bounds, changes a drill diameter, changes a BOM designator, and
changes a placement side. Every changed package must be rejected.

The deadline replay also checks that an interrupted export leaves the requested package path absent. The saved board remains available for the successful export.
