# Desktop workflow qualification

`scripts/verify-desktop-workflow.py` runs one coupled saved-project replay. It
copies the historical `integrations/metis-probe/tests/fixtures/prior-divider-v3.elcp`
fixture, opens a real desktop window, and uses operating-system keyboard input
to select occurrence 2 and change its model from `R1k` to `R2k`. The committed
252-byte fixture has SHA-256
`1e805deab35b8d2d2599595b421dc879ad7a571626d4468063d8f2abbe74f209`
and came from the `electra-schematic` v3 writer at commit
`32cbf3ca6782212a0aa1d88d4093880c0444a947`.

The replay checks the original 1 kΩ / 1 kΩ divider at 0.5 V. Changing the
upper resistor to 2 kΩ gives 1/3 V at a 1 V drive. The window result is checked
against that analytical ratio and the independent `electra dc` output. The
edited occurrence and model reported by the reopened window become the board
backannotation input; a disconnected command replay cannot satisfy the check.

The board boundary starts from the committed clean four-layer KiCad fixture.
Bindings map occurrences 1–3 to stable footprint UUIDs. The replay saves the
edited occurrence value, runs KiCad's JSON DRC with zero error and unconnected
items, then calls
`electra_pcb.fabricator.export(board_path, output_dir, kicad_cli=..., reader=...)`.
The Rust reader independently compares Gerber X2 copper, Excellon holes, board
outline, placement, bill of materials, and layer-map output with the saved
board. The replay checks the exported file set and reader counts, reopens the
board and schematic, and compares occurrence 2 as `R2k` in both.

Atomic-save coverage writes half of a real serialized replacement into the
production staging path and interrupts before rename. A separate test process
reopens the preserved v3 project, verifies its old `R1k` value, performs the
next production save, and reopens `R2k`. The desktop replay also preserves the
existing destination when a stale staging file blocks save.

`.github/workflows/native-schematic.yml` executes the same replay on Windows,
Ubuntu, and macOS. Windows uses the Metis native host. Unix uses a minifb window
over the same Metis framebuffer and its Unicode input callback. Windows input
uses the window message queue, Linux uses focused XTEST input under Xvfb, and
macOS uses Quartz events targeted at the editor process. Every job installs
KiCad 9 with an importable `pcbnew` interpreter, runs the real DRC and package
export, and preserves the replay log.

## Observed desktop replay

The Windows, Ubuntu and macOS jobs reopened the 252-byte v3 project, changed the upper divider resistor from 1 kΩ to 2 kΩ, and recovered the updated value from both the schematic and the board. The measured tap moved from 0.5 V to one third of a volt. Each job passed the zero-error DRC, fabrication readback and interrupted-save checks. [Three-platform run](https://github.com/ryancinsight/electra/actions/runs/46196544359)

## Passive piezoelectric load coupon

The [electrical port project](../../integrations/kicad-board/piezo_port/README.md) couples a passive load model to a two-layer test board. On the Windows KiCad 9.0.2 replay all 35 voltage, current and power comparisons passed. The maximum relative complex or real discrepancy was 3.44 × 10⁻¹⁴. DRC reported zero errors and unconnected items. Readback recovered all three placements and four plated holes. Swapping the input pad net or doubling the motional resistance failed the corresponding comparison.
