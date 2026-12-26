# Physical interfaces and file units

The v0.9.0 source uses Aequitas for electrical and hydraulic solver quantities.
Board file coordinates, solver-provider buffers and presentation coordinates have
different representations. Convert at the boundaries below before comparing values.

## Reproducing the public interface inventory

Use a single checkout for both Rustdoc and the reader. With nightly Rustdoc, set
`RUSTDOCFLAGS=-Z unstable-options --output-format json` for the following commands.
Generate public documentation without `--document-private-items`.

```sh
cargo +nightly doc --locked --workspace --lib --no-deps
cargo +nightly doc --locked --manifest-path integrations/iris-ac/Cargo.toml --lib --no-deps
cargo +nightly doc --locked --manifest-path integrations/leto-direct/Cargo.toml --lib --no-deps
cargo +nightly doc --locked --manifest-path integrations/metis-probe/Cargo.toml --lib --no-deps
python scripts/list-physical-interfaces.py "<shared target directory>/doc"
```

The reader emits one JSON record per locally defined function, field, type alias,
associated type or associated constant with a public Rustdoc entry and a source
span. It traverses nested arguments, returns and callback types. Records carry
their crate, source line and compiler-reported type names. On v0.9.0 this gives
876 records in nine libraries, including discrete and dimensionless interfaces.
The place-study integration is an executable. The command-line and file interfaces
below are reviewed separately from library signatures.

## Model and provider boundaries

| Boundary | Physical interpretation and representation |
| --- | --- |
| Network | Branch conductance, prescribed potentials, injections, reactions and absolute residuals use `Quantity<f64, D>`. Electrical instantiations use S, V and A. Hydraulic instantiations use m³/(s·Pa), Pa and m³/s. Solver order, endpoints and sweep count are indices or counts. A relative residual threshold is dimensionless. |
| Circuit | Device models, sweeps, `TranSpec`, `Transient`, `InitialConditions` (`.ic`), `ShootingSpec`/`ShootingResult` (Shooting-Newton PSS with Floquet stability), `SmallSignal` (including `pole_zero` -> `PoleZeroSpec`/`PoleZeroResult` and `noise_sweep`/`noise_sweep_with_flicker` -> `FlickerNoise`/`NoiseSpec`/`NoisePoint`/`NoiseSummary` using CODATA 2018 `BOLTZMANN_CONSTANT` and `ELEMENTARY_CHARGE`), `AcExcitation`, `HarmonicBalanceSpec`/`HarmonicBalancePoint`/`HbExcitation`, `TwoToneHbSpec`/`TwoToneHbPoint`, `NodeStats` (Monte Carlo), `Study`, `StorageCurve`, and results carry Aequitas voltage, current, time, frequency, angle, resistance, conductance, capacitance, inductance, and energy quantities. Threshold and saturation voltages use V. A power calculation multiplies the signed terminal current and voltage. Sparse direct-provider matrix entries, right-hand sides and solutions (including `SmallSignal`'s real block `[[G, -ωC], [ωC, G]]`, transposed adjoint noise solve, and `HarmonicBalance`'s Fourier Jacobian backed by `direct::sparse::Replay`) are normalized scalar buffers. The owning solver restores node potentials and source currents before checking physical residuals. |
| AC | Frequency is Hz, impedance Ω, capacitance F, inductance H, temperature K and voltage noise PSD V²/Hz. Gain and power-wave reflection/transmission are dimensionless. `PhasorSum` accepts scalar complex contributions and relies on the caller to supply a common unit. `TwoPort` coefficients, passivity margins and modal gains also use arithmetic scalars. `touchstone::{Touchstone1P, Touchstone2P, TouchstoneNP, MixedMode4P, MixedModePoint}` (v1 `.sNp` and v2.0 `Full`/`Lower`/`Upper`, `Z`/`Y` conversion, Jacobi passivity, Kurokawa `renormalize`, Redheffer `cascade`/`deembed_left`/`deembed_right`, Bockelman–Eisenstadt `to_mixed_mode`/`to_single_ended`) expose Aequitas `Frequency` and `ElectricalImpedance` references/samples (`from_impedances` takes `ElectricalImpedance<Complex64>`, `from_lines` evaluates `Line`). `vector_fit::{fit_rational, real_eigenvalues}` takes Aequitas `Frequency` samples and evaluates via `RationalModel::at(Frequency)`. `ibis::{IbisFile, IbisModel, IbisTable, IbisRamp, IbisCorner, IbisTriple}` parses IBIS v5/v6 `.ibs` I-V/ramp tables with typed corner lookups and `output_impedance`. `eye::{EyeSpec, EyeMetrics, analyze_pulse_response, analyze_rational_channel, analyze_line_channel}` evaluates statistical NRZ eye height, width, ISI PDF, Gaussian tail BER, and vertical bathtubs. |
| Board | `Nm(i64)` stores signed integer nanometres. Coordinates, diameters, widths and clearances use it or an explicitly named integer grid at interchange. In `electra-board 0.10.0`, Euclidean segment/polygon distances, per-layer route lengths, and differential-pair lengths/margins (`PairMargins`, `Point::euclid`, `dist_point_seg`, `dist_seg_seg`, `diff_pair_layer_segment_lengths`, `Nm::length`/`Nm::from_length`) use Aequitas `Length`. `kicad::KicadPcb` reads `.kicad_pcb` files of KiCad 9 (`20241229`) to KiCad 10 (`20260206`) and writes those of KiCad 9, exposing `outline_size() -> Option<(Length, Length)>` and `to_board<S>` for native DRC. Signed orientation is twice the triangle area in nm². Component rotation is exposed in degrees. |
| Board field | Via lengths and separations use Aequitas `Length`, resistivity is Ω·m, thermal resistance is K/W and temperature rise is a temperature difference. The uniform routed rail converts board geometry to SI at the solver boundary. In `electra-board-field 0.13.0`, `SeriesLoop`, `ShuntSection`, and `CoupledShunt` (including `to_touchstone_4p` and `to_lossy_touchstone_4p` modal 4-port export) expose typed `ResistancePerLength`, `MagneticPermeability`, `Permittivity`, `ElectricalImpedance`, `Time`, `Frequency`, `Length`, and `Dimensionless` outputs. The PDN output is complex port impedance. [Rail contract](field/ports.md) · [PDN regime](field/pdn.md) |
| Schematic | Pin, occurrence, sheet, bus and net identifiers have no SI unit. A stored model key is a string. Its bound electrical model assigns the physical meaning. Changing a net label cannot change a unit. `kicad::Document` accepts the schemas of KiCad 9 (`20250114`/`20241209`) to KiCad 10 (`20260306`/`20251024`); `extract_schematic` and `extract_hierarchy` / `extract_hierarchy_from_path` resolve single- and multi-sheet connectivity plus `expand_bus_name` buses on the 100 nm grid of KiCad with cycle detection, and `to_spice_netlist` exports SPICE cards. Values keep the prefixes of KiCad, where `M` is a million, and become those of SPICE. |
| Iris and Metis | Spectra borrow Aequitas frequency and gain, voltage or noise arrays. Cursor readbacks expose dB of gain, dBV relative to 1 V RMS, or V/√Hz. A projected mesh vertex has x/y in framebuffer pixels and depth in the source mesh's camera-space length units. Panel size, pointer position and hit regions are in pixels. `Point3` and mesh extents carry floating-point millimetres. |

## Persisted values and display readback

| Format | Units, conversion and replay |
| --- | --- |
| DC and AC decks | The element and positional field select the physical dimension. Case-insensitive `m` scales by 10⁻³ and `meg` by 10⁶. Unit-suffixed hierarchical parameters also carry their declared dimension. The unqualified numeric token alone cannot identify the physical dimension. [Deck grammar](hierarchical-netlists.md) |
| DC probes and sweeps | Node voltages and passive-sign element currents carry explicit V/A text. Diagnostics report KCL in A and source-voltage residual in V. Probe and sweep output use twelve fractional mantissa digits; residual diagnostics use six. The test `probe_text_preserves_unit_sign_and_display_precision` reads back a rounded voltage, load current and negative source current. |
| AC interchange | RC CSV carries Hz, Cartesian and magnitude gain, phase in degrees and real/imaginary Ω. Noise CSV uses Hz and V²/Hz. Transformer and PDN exports distinguish an open port from a finite impedance. Nodal AC matrix rows tag boundary V, matrix S and right-hand-side A. The separate Leto solution CSV emits a node identifier and its Cartesian phasor voltage in volts (`node,real_V,imag_V`). The diagnostic reports maximum Kirchhoff current-law residual in amperes. The [Leto bridge test](../integrations/leto-direct/tests/ac_solution.rs) reconstructs the node phasors from the CSV and checks the bridge current against its closed-form solution. The test `displayed_rc_columns_round_trip_to_typed_solver_values` checks all seven response columns after decimal parsing. The Iris CLI replay independently checks the reopened voltage and current probes. |
| Restart and project | `ERLC0001` stores a little-endian step index followed by binary64 Ω, H, F, s, V and A. Restoring a different field order changes the resumed trajectory. The ELCP connectivity versions store identities, roles, topology, labels, model keys and hierarchy. [Checkpoint replay](../crates/electra-circuit/tests/rlc_checkpoint.rs) · [Project replay](board/desktop-workflow.md) |
| Fabrication and mechanical | The board snapshot labels layers and nets. Pad centres, feature and outline coordinates, and hole diameters are integer nm. Gerber/Excellon use their declared unit and coordinate grid. KiCad placement uses mm and degrees; the reader converts to nm and 10⁻⁴ degree ticks and checks the side. The mechanical exchange requires `mesh mm 1` and finite vertex coordinates. [Manufacturing comparison](board/fabrication.md) · [STEP readback](board/mechanical.md) |
| Field-map file | Header origin and pitch, trace displacement and width are mm. Thickness is µm, resistivity Ω·m, temperature coefficient K⁻¹, thermal resistance K/W and applied current A. Net IDs and raster indices are discrete. Voltage and temperature fields retain V and K at cursor readback. [Map schema and scales](field/ports.md) |

## Graphical surfaces

| Surface | Provider path and evidence |
| --- | --- |
| Schematic and console | Windows draws through Metis. Linux and macOS present a Metis framebuffer through minifb. Metis supplies input vocabulary and the workbench binds selection to the saved schematic. The portable view renders a text table. [Three-platform workflow](board/desktop-workflow.md) |
| Probe curves and field overlay | Iris owns the borrowed spectral/field views. The Windows editor draws the curves and voltage/thermal overlays on the Metis framebuffer. The same view provides the selected value. The Unix native replay establishes edit/simulation/recovery; it does not exercise these Windows-only drawing paths. [Iris probe tests](../integrations/iris-ac/tests/probe.rs) · [Field readback](../integrations/metis-probe/tests/overlay.rs) |
| Mechanical preview | OpenCASCADE reads STEP and produces millimetre-space facets. The Electra presenter projects them and writes the Metis/Iris framebuffer as a PPM. [Preview and independent geometry](board/mechanical.md) |

The [support register](design-evidence.md) records competitor workflows and the
extent of interoperability. In particular, the integer coordinate format preserves
KiCad grid identities, while the floating-point geometry APIs leave unit
enforcement to the caller. The scientific-format DC readout is a rounded display.
The binary restart and typed solver output serve applications requiring full precision.
