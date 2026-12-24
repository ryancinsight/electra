# Capture-to-board editing

Electra's board tools operate on KiCad 9 boards and footprint libraries through the native pcbnew bindings. The physical layout lives in the KiCad file. A JSON binding document maps schematic occurrence and pin IDs to footprint UUIDs and physical pad numbers. A pair constraint keeps its numeric ID and two capture endpoints across reference-designator and pad-net edits.

## Run the editor

Build the Rust executables and put the output on the path. Use a Python interpreter with KiCad 9 pcbnew.

```sh
cargo build --locked -p electra-board -p electra-schematic --bins
export PATH="$PWD/target/debug:$PATH"
cd integrations/kicad-board
/usr/bin/python3 -m electra_pcb project.kicad_pcb bindings.json init --width-nm 40000000 --height-nm 28000000 --layers 4
/usr/bin/python3 -m electra_pcb project.kicad_pcb bindings.json edit placement.json
/usr/bin/python3 -m electra_pcb project.kicad_pcb bindings.json bind 1 J1 1=1 2=2
/usr/bin/python3 -m electra_pcb project.kicad_pcb bindings.json edit eco.json
/usr/bin/python3 -m electra_pcb project.kicad_pcb bindings.json rule 17 1.1 1.2 23000000 500000
/usr/bin/python3 -m electra_pcb project.kicad_pcb bindings.json probe 1 1
/usr/bin/python3 -m electra_pcb project.kicad_pcb bindings.json check
```

A placement file contains actions such as the following. Supply an installed footprint library path for your system.

```json
[{"op":"place","library":"/usr/share/kicad/footprints/Resistor_SMD.pretty","name":"R_0603_1608Metric","reference":"J1","position":[6000000,8000000]}]
```

An ECO file can contain `[{"op":"eco","schematic":"project.elcp","references":{"1":"R1"}}]`. The command reads the actual ELCP pin table, reconnects bound pads and updates the requested references. Physical net names use `N` followed by the stable ELCP net ID. A physical pad can occur several times on one footprint. Each occurrence of the same pad number receives the same connection. An `undo-eco` action reverses the last ECO in that command session. Locked targets and missing pins fail before the board file is replaced.

The `layout` edit action translates a complete routed block from another KiCad board using `board`, `offset`, and explicit `references` and `nets` maps. Matching copper stacks are required. Each placed footprint, pad, track, via and zone receives a new UUID. The destination retains its own board outline. Nested groups and footprint zones require a separate binding and are rejected. The [layout replay](../../integrations/kicad-board/layout_replay.py) places two independently mapped copies, renames a component through an ECO and preserves the unrelated locked footprint.

Other edit actions include `track` (net, layer, start, end, width), `via` (net, position, diameter, drill), `zone` (net, layer, points) and `keepout` (layer, points). Distances use integer nanometres. The `locate` command maps a board pad UUID back to its capture occurrence and pin. The `net-class` command accepts a class name, width, clearance and one or more schematic net IDs and updates the matching KiCad project file.

## Qualification and limits

The [four-layer replay](../../integrations/kicad-board/verify.py) places two copies of a footprint and a third locked part, applies and reverses an ECO, routes both pair members across F.Cu and B.Cu through four vias, and creates an internal copper zone and a keepout. It reopens the board, verifies pad, track and via positions and identities, checks drill diameters and zone boundaries, and compares IPC-2581 stack layers before and after a second save. The footprint library is independently read and exported with KiCad.

Rule 17 allows 23 mm per member and 0.5 mm absolute skew. Two 20 mm conductors have +3 mm length and +0.5 mm skew margin. A connected 4 mm detour produces −1 mm and −3.5 mm respectively. Undoing the detour restores both original margins. Length is planar track centreline distance. The pair checker rejects arcs and missing members and excludes via barrel length.

The native contact checker sweeps straight copper segments, circular pads and round vias in left-edge order. Active objects are kept in horizontal strips about as high as the mean object, so each object meets only its neighbours above and below. The sweep filters by copper-layer span and exact projected vertical extents before evaluating segment distance, and uses a disjoint-set forest for connectivity. Its storage scales with objects, independent of routing-grid pitch. Clearance equality is legal and electrical contact between different nets is a short. KiCad DRC handles the full padstack, shapes, pours, local rules and board outline. The native subset defers open checks on nets with unsupported pads, arcs or filled zones. The combined check returns failure for findings from either engine. The fixture injects and repairs short, open, clearance, drill and ring faults on the same board.

### Sparse copper timing and peak memory

The [standalone benchmark](../../crates/electra-board/examples/copper_scale.rs) checks two round pads and one straight track per net. Adjacent columns satisfy the clearance rule. The table gives medians from 11 separate release processes on a Linux x86-64 AMD EPYC 9V74. Time covers the native DRC pass only. Peak RSS from `wait4` includes fixture construction and the Rust runtime.

| Nets | Copper primitives | DRC time | Peak process RSS |
|---:|---:|---:|---:|
| 100 | 300 | 20 µs | 1,084 KiB |
| 1,000 | 3,000 | 220 µs | 1,332 KiB |
| 10,000 | 30,000 | 2.644 ms | 3,664 KiB |

Run `cargo run --release --locked -p electra-board --example copper_scale -- 10000`. Pass `1000 rows` to rotate the same geometry so objects on separate nets share horizontal extents. The vertical strips keep the work near-linear in this case. Objects whose bounds, with the clearance, overlap many others still meet each of them.

On macOS arm64 with Rust 1.97.0, 11 interleaved release-mode runs against the [v0.9.5 polygon candidate](https://github.com/ryancinsight/electra/pull/115) measured medians of 62.35 ms before and 12.07 ms after on the 3,000-object rows. Peak live DRC heap fell from 72,576 to 50,352 bytes, excluding input construction. The 30,000-object columns measured 1.38 ms before and 1.26 ms after, with about 503 kB peak live DRC heap in both runs. Both fixtures reported zero violations.

### Compact copper contact in 0.9.6

The sweep, connectivity forest and terminal representatives share 32-bit indices when the conductor count fits in `u32`. A monomorphized `usize` path supports larger counts. Both paths keep the original object IDs in their findings. The sweep checks retained candidates during active-set compaction and uses 64-bit projected extents. The coordinate validation bounds every possible gap between projected endpoints, so widths and clearance can be capped at that bound during overlap tests. The left-edge sort uses the original width, preserving order even at extreme widths.

The table compares 0.9.5 and 0.9.6 on macOS arm64 with Rust 1.97.0. Each time is the median per check from 11 interleaved release trials. Peak live heap covers the checker, with fixtures built outside the timed region and findings counted without storing them. The columns and rows use the standalone fixture above. The isolated fixture removes the connecting traces from the columns. The coincident fixture overlays all columns.

| Layout | Objects | 0.9.5 median | 0.9.6 median | 0.9.5 peak bytes | 0.9.6 peak bytes |
|---|---:|---:|---:|---:|---:|
| Columns | 30,000 | 1.266 ms | 1.248 ms | 502,752 | 316,112 |
| Rows | 3,000 | 11.712 ms | 6.673 ms | 50,352 | 31,672 |
| Isolated terminals | 20,000 | 0.786 ms | 0.801 ms | 422,752 | 276,112 |
| Coincident conductors | 600 | 2.598 ms | 2.454 ms | 10,032 | 6,312 |

A seeded comparison against 0.9.5 matched the count and ordered fingerprint for 1,373,060 findings across 2,048 boards. The regression suite also compares the compact and wide paths directly and checks extreme dimensions and clearance.

### Strips of active copper

Until 0.9.20 the sweep compared each object with every active object. It now compares it with the objects in the strips it reaches. The table compares both versions on x86-64 Linux with Rust 1.97.0. Times are the minimum of five runs on a shared host. Peak heap is from DHAT and includes the fixture.

| Layout | Objects | Time before | Time after | Peak heap before | Peak heap after |
|---|---:|---:|---:|---:|---:|
| Columns | 30,000 | 19.4 ms | 13.6 ms | 2,476,708 B | 2,476,708 B |
| Rows | 3,000 | 31.5 ms | 0.47 ms | 248,292 B | 347,468 B |
| Rows | 30,000 | 5,892 ms | 14.1 ms | 2,476,732 B | 3,468,708 B |

Rows need more memory because every object is active at the end. A comparison on 4,000 random boards matched the ordered fingerprint of all 2,943,714 findings.
