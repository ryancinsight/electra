# EDA and Circuit-Simulation Parity Gap Analysis

This document records a feature-by-feature gap analysis of `electra` against widely used
electrical engineering, schematic capture, PCB layout, circuit simulation, and RF/SI/PI
tools, together with the disposition of each item and its verification evidence.

Dispositions:
- **Full Parity**: Complete contract implemented in pure Rust with zero new external direct dependencies, typed with Aequitas SI quantities at physical boundaries, and covered by tests.
- **Qualified Subset**: Core engineering workflow implemented and verified with explicit, documented scope boundaries.
- **Deferred / Phased Roadmap**: Outside current zero-dependency headless scope; recorded here with rationale and dependencies.

## 1. SPICE / Analog & Mixed-Signal Simulators (ngspice 42, SPICE3f5, LTspice, PSpice, QSPICE)

| Capability | Reference Tools | Disposition | Electra Implementation & Evidence |
| --- | --- | --- | --- |
| Linear MNA DC / OP / DC Sweep / AC / Transient (`R`, `C`, `L`, `V`, `I`, `E`, `F`, `G`, `H`, `K`) | ngspice, SPICE3, LTspice | Full Parity | `crates/electra-circuit/src/analysis/mna`, `tests/spice_deck.rs`, `tests/ac_netlist.rs` |
| Nonlinear semiconductor `.model` & instance parsing (`D`, `Q` NPN/PNP, `M` NMOS/PMOS) | ngspice 42, SPICE3, LTspice | Qualified Subset | `crates/electra-circuit/src/netlist/nonlinear.rs` (`parse_nonlinear`, `parse_nonlinear_file`, `looks_nonlinear`). Covers Gummel–Poon BJT, Shichman–Hodges Level-1 MOSFET (including `PMOS` VTO polarity mirroring and `GAMMA`² body factor), junction/breakdown diodes (`BV`/`IBV`/`NBV`). Tested against all 6 unmodified ngspice 42 decks in `tests/spice_nonlinear_decks.rs`. |
| `.param name=expr` and `{expr}` evaluation | ngspice, LTspice, PSpice | Full Parity | `crates/electra-circuit/src/netlist/expr.rs`: zero-dependency recursive-descent evaluator with `+ - * / ^ **`, SI suffixes, `pi`/`e`, `abs sqrt exp ln log log10 sin cos tan min max pow pwr`, forward-reference resolution, and cycle detection. |
| `.temp` / `TNOM` temperature scaling | ngspice, SPICE3 | Full Parity | `parse_nonlinear` converts °C → K (default 300.15 K) and feeds temperature-scaled models in `semiconductor::temperature`. |
| `EXP(...)` transient waveform | ngspice, SPICE3, LTspice | Full Parity | `crates/electra-circuit/src/netlist/waveform.rs` (`Waveform::Exp`, `Piece::Exp`) with ngspice defaults (`td1=0`, `tau1=edge`, `td2=td1+edge`, `tau2=edge`). |
| `.ac DEC/OCT/LIN` sweep & `AC mag [phase_deg]` phasors | ngspice, SPICE3, LTspice | Full Parity | `crates/electra-circuit/src/analysis/ac_spec.rs` (`AcSpec`, `AcSweepKind`), CLI `electra ac FILE` emitting `freq_Hz,node,real_V,imag_V,mag_V,phase_deg`, verified in `tests/spice_nonlinear_decks.rs`. |
| `.control`/`.endc` scripted runs | ngspice | Qualified Subset | Executes `dc`, `tran`, and `ac` directives; ignores plotting/shell commands (`op`, `set`, `wrdata`, `save`, `let`, `plot`, `print`, `run`, `quit`, `echo`, `alter`, `option`, `options`, `end`). |
| `.options` (`gmin`, `reltol`, `abstol`, `vntol`, `itl1`/`itl2`) | ngspice, SPICE3 | Qualified Subset | Parsed into `NewtonOptions` via `Settings::newton_options`; residual checks remain enforced at Electra's normalized balance tolerances (stricter than ngspice defaults). |
| Hierarchical subcircuits (`.subckt`, `.ends`, `X`, `.include`) | ngspice, LTspice, PSpice | Qualified Subset | Linear hierarchy in `netlist/hierarchy`; nonlinear `.include`, nested `.subckt`/`.ends`, `X` instantiation with local model/node/parameter scoping and `B`-expression node rewriting in `netlist/nonlinear.rs` (`tests/roadmap_parity.rs`). Encrypted vendor libraries remain deferred. |
| Behavioral sources (`B` — `I=expr`, `V=expr`) | ngspice, LTspice, QSPICE | Full Parity | `crates/electra-circuit/src/netlist/behavioral.rs` (`BehavioralExpr`, `BehavioralSource`): zero-dependency AST + exact forward-mode AD (`V(n)`, `V(a,b)`, math funcs, `uramp`, `u`, `if(cond,a,b)`, comparisons), wired into DC, DC sweep, small-signal AC, transient, and Harmonic Balance (`tests/roadmap_parity.rs`). |
| `SFFM(...)` and `AM(...)` transient waveforms | ngspice, SPICE3, LTspice | Full Parity | `crates/electra-circuit/src/netlist/waveform.rs` (`Waveform::Sffm`, `Waveform::Am`, `Piece::Sffm`, `Piece::Am`) with analytic `at`, `size`, `slope`, and `AM` delay corner (`tests/roadmap_parity.rs`). |
| BSIM3/4, VBIC, Verilog-A, encrypted vendor libraries | ngspice, QSPICE, PSpice | Deferred / Phased Roadmap | Requires compact-model compilation or vendor NDA decoders outside current pure-Rust zero-dependency core. |
| DC sensitivity, corner analysis, deterministic Monte Carlo | LTspice, PSpice, Spectre | Full Parity | `crates/electra-circuit/src/analysis/stats.rs` (`dc_sensitivity`, `corner_analysis`, `monte_carlo`, `SplitMix64` + Box-Muller, Aequitas `ElectricPotential` stats). Tested in `tests/roadmap_parity.rs`. |
| Single-tone multi-harmonic balance (PSS / THD) | Spectre, ADS, QSPICE | Qualified Subset | `crates/electra-circuit/src/analysis/mna/nonlinear/hb.rs` (`HarmonicBalanceSpec`, `HarmonicBalancePoint`, `HbExcitation`): real Fourier basis, sparse LU Newton with amplitude continuation & backtracking line search (`tests/roadmap_parity.rs`). Multi-tone HB, pole-zero, and shooting-Newton PSS remain deferred. |
| SPICE3 / ngspice `.raw` ASCII & binary I/O | ngspice, LTspice | Full Parity | `crates/electra-circuit/src/raw.rs` (`RawFile`, `RawData`, `RawPlotKind`, `RawVariable`, `from_dc_sweep`, `from_ac_sweep`, `from_transient`, `write_ascii`, `write_binary`, `parse`) plus CLI `--raw OUT.raw` on `dc`/`ac`/`tran` (`tests/roadmap_parity.rs`). Interactive waveform UI lives in `integrations/iris-ac`. |

## 2. Schematic Capture & PCB Layout (KiCad 9/10, OrCAD X, EasyEDA Pro, DipTrace)

| Capability | Reference Tools | Disposition | Electra Implementation & Evidence |
| --- | --- | --- | --- |
| KiCad 9 & 10 `.kicad_sch` / `.kicad_sym` parsing & property editing | KiCad 9 (`20250114`/`20241209`), KiCad 10 (`2026YYYYMMDD`) | Full Parity | `crates/electra-schematic/src/kicad/mod.rs` (`version`, `major_version`), `tests/kicad.rs`, `tests/kicad_extract.rs`. Preserves unknown subtrees losslessly. |
| Schematic connectivity extraction, cross-sheet hierarchy, buses & SPICE export | KiCad eeschema, OrCAD X, DipTrace | Full Parity | `crates/electra-schematic/src/kicad/extract.rs` (`Document::extract_schematic`, `extract_hierarchy`, `extract_hierarchy_from_path`, `expand_bus_name`, `ExtractedSchematic::to_spice_netlist`). Union-find connectivity on 0.01 mm integer grid across transformed pins, wires, buses, junctions, labels, sheet pins, and GND power symbols with cycle detection and `/SheetName/...` scoping (`tests/kicad_extract.rs`). |
| KiCad 9 & 10 `.kicad_pcb` parse, write, and `Board<S>` conversion | KiCad 9 (`20241229`), KiCad 10 (`20260206`) | Qualified Subset | `crates/electra-board/src/kicad/{read,pcb,write,curve}.rs` (`KicadPcb::parse`, `write`, `copper_layer_count`, `outline_size`, `to_board`). Reads nets by number and by name, pads with shape, size and hole, tracks, arcs, vias, zones with their fills, keepouts, and the edge with its curves, also of footprints. `omitted` lists copper without a place here, such as text on copper or custom pad shapes, and `write` refuses to lose it. Read 196 of the 198 boards of the KiCad test data in this range of versions (the other two are malformed), and each written board reads back equal. |
| Native grid-free DRC (short, clearance, open, drill, annular ring) | KiCad DRC, OrCAD X, DipTrace | Full Parity | `crates/electra-board/src/rules/contact.rs` (`check`), exercised on KiCad-imported boards in `tests/kicad_pcb.rs`. |
| Differential-pair length & skew constraints | KiCad, OrCAD X, DipTrace | Full Parity | `crates/electra-board/src/rules/mod.rs` (`PairRule`, `PairMargins`), typed with Aequitas `Length`. |
| Gerber X2 / Excellon / assembly / STEP exchange | KiCad, EasyEDA Pro, DipTrace | Qualified Subset | `crates/electra-board/src/fabrication/*`, verified in unit tests and `docs/board/fabrication.md`. |
| Proprietary binary EDA formats (`.brd`, `.pcbdoc`, `.schdoc`, `.dch`) | OrCAD/Allegro, Altium, DipTrace | Deferred / Phased Roadmap | Proprietary closed formats; interchange relies on KiCad S-expression, SPICE, Gerber X2, Excellon, STEP, and Touchstone. |
| Interactive multi-layer push-and-shove router & 3D MCAD editor | KiCad Pcbnew, OrCAD X, EasyEDA Pro | Deferred / Phased Roadmap | Headless placement/routing/rules exist in `electra-board`; interactive GUI routing belongs in downstream UI integrations. |

## 3. RF / Signal Integrity / Power Integrity Tools (QUCS, scikit-rf, Keysight ADS, Ansys SIwave)

| Capability | Reference Tools | Disposition | Electra Implementation & Evidence |
| --- | --- | --- | --- |
| Touchstone v1 `.s1p` and `.s2p` parse/write (`HZ`/`KHZ`/`MHZ`/`GHZ`, `RI`/`MA`/`DB`) | QUCS, scikit-rf, ADS, SIwave | Full Parity | `crates/electra-ac/src/touchstone.rs` (`Touchstone1P`, `Touchstone2P`, `FreqUnit`, `DataFormat`, `TouchstoneError`). Handles `!` comments, wrapped records, strict positive increasing frequency validation, `freq S11 S21 S12 S22` ordering. |
| S-parameter conversion (`Z -> .s1p`, `Line -> .s2p`), passivity & reciprocity checks | scikit-rf, ADS, SIwave | Full Parity | `Touchstone1P::from_impedances`, `Touchstone2P::from_lines`, `is_passive` (exact 2×2 largest singular value), `max_reciprocity_error`. Tested in `crates/electra-ac/tests/touchstone.rs`. |
| Lossy transmission line (`RLGC`, skin effect, dielectric loss) | QUCS, ADS | Full Parity | `electra_ac::interconnect::Line`, `electra_board_field::trace::SeriesLoop` & `ShuntSection`. |
| Coupled differential/two-trace even/odd RLGC & crosstalk (`NEXT`/`FEXT`) | ADS, SIwave, Polar Si9000, KiCad calculator | Full Parity | `crates/electra-board-field/src/trace/coupled.rs` (`CoupledShunt::microstrip`, `stripline`), reusing `shunt.rs` BEM panels & image series. Exposes `differential_impedance`, `common_impedance`, `capacitive_coupling`, `inductive_coupling`, `near_end_crosstalk`, `far_end_crosstalk`. Tested in `crates/electra-board-field/tests/coupled_trace.rs`. |
| Touchstone v2.0 / N-port (`.sNp`), `Z`/`Y` conversion & passivity | scikit-rf, ADS, SIwave | Full Parity | `crates/electra-ac/src/touchstone.rs` (`TouchstoneNP`, `MatrixFormat` `Full`/`Lower`/`Upper`, `TwoPortOrder`, per-port `[Reference]`, cyclic Jacobi Hermitian passivity check, pivoted complex LU `to_z_parameters`/`to_y_parameters`, `write_v2`). Tested in `crates/electra-ac/tests/touchstone.rs`. |
| Vector fitting rational macromodeling & SPICE `.subckt` export | scikit-rf, ADS, SIwave | Full Parity | `crates/electra-ac/src/vector_fit.rs` (`fit_rational`, `VectorFitOptions`, `RationalModel`, `to_spice_subckt`): pure-Rust Relaxed Vector Fitting (Gustavsen & Semlyen 1999/2006) with frequency normalization, Householder QR least squares, Francis double-shift QR eigensolver, and LHP stability enforcement. Tested in `crates/electra-ac/tests/vector_fit.rs`. |
| Full-wave 3D EM (FEM/MoM/FDTD), IBIS/IBIS-AMI, eye-diagram/BER statistical analysis | ADS, SIwave, HFSS | Deferred / Phased Roadmap | Quasi-static 2D BEM and volume-integral RLGC are solved natively; full-wave 3D EM requires external field solvers. |

## 4. Diagnostic & Architectural Boundaries

- **Zero new external direct dependencies**: All parity modules are pure Rust using only workspace crates (`aequitas 0.14.0`, `eunomia 0.13.16`, `athena-core 0.8.0`) and `std`. Enforced by `scripts/check-dependencies.py`.
- **No cross-repo redundancy**: Dimensional analysis lives solely in `aequitas`, linear solver traits/GMRES in `athena-core`, complex scalar primitives in `eunomia`, and direct sparse provider adapters in `integrations/leto-direct`.
- **Diagnostic precision**: Electra enforces normalized KCL/source-balance residuals strictly tighter than ngspice 42 defaults. CODATA 2018 `k/q` is used in production; ngspice 42 reference comparisons scale temperature by the CODATA 2014/2018 ratio (`3.4e-7`) to isolate device-model agreement.
