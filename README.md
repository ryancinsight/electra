# Electra

Electra combines typed circuit simulation, measured RF networks, schematic analysis, PCB routing, field analysis and design review. The [capability comparison](docs/parity-gap-analysis.md) identifies supported workflows and their limits. The [engineering audit](gap_audit.md) links the test evidence and open gaps. See the [changelog](CHANGELOG.md) for the coordinated pre-1.0 migrations.

Electra includes a Windows schematic editor with hierarchical channels, electrical rule checks, shared DC simulation and typed voltage/current plots. [Native editor guide](docs/native-editor.md)

Electra can edit a four-layer KiCad board from its schematic pin identities and check its copper, drill and differential-pair margins. [Board editor guide](docs/board/editor.md)

Electra can review a KiCad schematic for parts beyond their ratings, missing pull-ups and clamps, and needless variety of parts, and says what each finding rests on. [Design review guide](docs/design-review.md) For a switched circuit it checks the gate times against the driver, every part against its rating under single faults, and the values that a simulation assumes. [Switching review guide](docs/switching-review.md)

Run `python3 scripts/v1-progress.py` to see the workspace version and completed acceptance checks for every milestone through 1.0. Each check has equal weight in the count. The [backlog](backlog.md) defines scope and release dependencies, and the [checklist](docs/checklist.md) records qualification evidence.

```sh
cargo run --locked --offline --bin electra -- ac-matrix examples/ac-bridge.cir 1000
cargo run --locked --offline --bin electra -- op examples/divider.cir
cargo run --locked --offline --bin electra -- op examples/rail.cir
cargo run --locked --offline --bin electra -- dc examples/controlled-sources.cir
cargo run --locked --offline --bin electra -- dc examples/transfer.cir
cargo run --locked --offline --bin electra -- op examples/floating-source.cir
cargo run --locked --offline --bin electra -- dc examples/hierarchical-divider.cir
cargo run --locked --offline --bin electra -- dc examples/hierarchical-divider.cir --solver mna
```

The divider yields 6 V at the tap and 3 mA through each resistor. The rail example distributes 100 mA and 200 mA to separate taps of a 5 V supply. Their expected voltages are 4.97 V and 4.95 V.

The flat AC reader exports the reduced complex nodal equations at a requested frequency. The [opt-in AC solver](docs/ac-direct.md) returns complex node voltages using pivoted LU through 128 free nodes per component and sparse elimination for larger trees, reducible cycles and narrow-band cores. It checks current balance from the original branches. [AC deck syntax and sparse CSV format](docs/passive-ac-stamps.md#flat-ac-netlists)

## Input and results

Each part occupies one line. Use `Rname a b ohms`, `Iname a b amperes` or `Vname a b volts`. `Cname a b farads` and `Lname a b henries` are an open circuit and a short at DC. A source also takes the SPICE form `[DC value] [SIN|PULSE|PWL(...)] [AC magnitude [degrees]]`, whose AC part has no effect on a DC result. A value can end in the symbol of its unit, as in `9V` or `2kOhm`. A resistor needs a positive, representable conductance. Current flows from a to b. A voltage source enforces Va − Vb between its terminals. Insert a zero-volt source in series to measure signed current. For independent-source decks, every node needs a path to reference node `0` through resistors or voltage sources. Cycles of independent ideal voltage sources yield a line-numbered diagnostic for incompatible imposed voltages or underdetermined branch currents. Names are ASCII-case-insensitive. Full-line comments begin with `*`, and `;` begins one after a card. A line that begins with `+` continues the card before it. The first line can be a title. SPICE takes any first line as one, but Electra reads a first line with a trait of a card as a card: a first word that holds a digit or begins with `X`, a number, node `0` or `gnd`, a parameter, an assignment, or a source with `AC` or `DC`. The command line prints the title it found, so that no part is left out unseen. `1A` is one ampere here, where SPICE reads 10⁻¹⁸. `1F` is a femtofarad in both. A final `.end` is optional.

Use E and G cards to sense a voltage difference, or F and H cards to sense the signed current of a named voltage source. The CLI selects MNA automatically for these circuits. In the example, a +2 mA probe current drives a −6 mA current mirror and a +4 V transresistance output. [Card syntax, feedback examples and qualification](docs/controlled-sources.md)

Primitive numeric literals and sweep values share one parser. It accepts decimal and scientific notation and the case-insensitive scale factors `T G MEG K MIL M U N P F`. For example, `1M` is 0.001 and `1MEG` is 1,000,000. The element or swept source supplies the physical unit. Unknown suffixes and trailing unit text produce a source-line error. The scale factors follow table 2.1 of the [ngspice manual](https://ngspice.sourceforge.io/docs/ngspice-46-manual.pdf).

Use `.subckt` and named Aequitas-typed parameters to instantiate a circuit repeatedly with private nodes. Load model files with `.include` and probe a branch by its instance path. The two-channel example produces 6 V and 3 V from one 9 V rail. See the [syntax, example and qualification results](docs/hierarchical-netlists.md).

Use `electra op FILE` for nominal bias and `electra dc FILE` with one `.dc SOURCE START STOP STEP` directive for a transfer sweep. In the example, `.dc Vin 0 3 500m` produces seven samples and the divider output rises from 0 to 2 V. The nominal 9 V supply still gives 6 V in `op` mode. The signed step can descend. A reachable endpoint is included, and a nondivisible interval ends at the last grid point inside the range.

Use `electra tran FILE` with one `.tran TSTEP TSTOP [TSTART [TMAX]]` directive to follow the circuit over time. The solver controls its error and does not depend on the print step. [Method, start and limits](docs/linear-transient.md). [Wires of one cable and the edges of a clock](docs/wire-bundles.md)

The Rust API accepts a typed voltage or current range through `Circuit::sweep_source`. Use `Circuit::dc_sweep` for a deck-defined range. Each call to `next_point` returns the excitation and borrows the voltages, device currents and residual data for that point. Copy any traces you want to retain before advancing. See the [verification and performance measurements](docs/dc-transfer.md).

The CLI reports node voltages, signed device currents and the maximum checked original-node KCL imbalance. It uses the built-in sparse direct solver unless you select another one. `--atol-amps`, `--atol-volts` and `--rtol` after the filename set the checks and default to 1e−12 A, 1e−12 V and 1e−10. [Method, accuracy and limits](docs/sparse-direct.md)

Select `--solver reduced` for preconditioned conjugate gradients on the node voltages of an independent-source deck. `--max-sweeps` sets its budget, 100,000 by default, and selects this solver when `--solver` is absent. The [floating-source qualification](docs/floating-sources.md) relates these controls to observed errors in individual probes. It returns an error if the budget runs out, or if rounding keeps the imbalance above the tolerance.

Select `--solver mna` for an operating point or transfer sweep with Athena Core. It solves node voltages and ideal-source currents together and checks current and voltage residuals separately. Use `--atol-volts` and `--max-iterations` for its source-voltage tolerance and iteration budget. `--max-iterations` selects this solver when `--solver` is absent. The Rust entry points are `operating_point_mna`, `dc_sweep_mna` and `sweep_source_mna`. [Equations, validation and measured cost](docs/modified-nodal-analysis.md)

For a dense direct solution, the opt-in Leto adapter reuses one pivoted factor across a DC sweep. It accepts up to 256 non-reference unknowns. [Usage, reference accuracy and memory cost](docs/pivoted-direct.md)

## RC frequency response

For a one-stage low-pass filter with a 1 kHz pole, this command prints three CSV rows with complex voltage gain, phase and output impedance.

```sh
cargo run --locked --offline -p electra-ac --bin electra-rc -- 100 10000 3 1000 1.5915494309189535e-7 0
```

At 1 kHz the gain is 0.5 − j0.5, the phase is −45°, and the output impedance is 500 − j500 Ω. Multiple stages account for the load each stage places on the preceding stage. [Model, units and numerical validation](docs/rc-frequency-response.md)

### Thermal noise

Add `--noise` and supply the series and shunt resistor temperatures in kelvin for each stage. For a 1 kΩ resistor at 300 K with a 1 kHz RC pole, the output density at the pole is 8.283894 × 10⁻¹⁸ V²/Hz. [CLI example, circuit law and verification](docs/thermal-noise.md)

## Capacitor-bank impedance

Sweep the input impedance of a 10 µF bulk capacitor in parallel with a 100 nF local capacitor. Each branch takes capacitance in farads, series resistance in ohms, and series inductance in henries.

```sh
cargo run --release --locked -p electra-ac --bin electra-pdn -- 100 100000000 101 10e-6 0.020 10e-9 100e-9 0.050 0.5e-9
```

The CSV reports the complex impedance and magnitude. The typed API also accepts DC. [Circuit model and verification](docs/capacitor-bank.md)

## Coupled windings and ideal transformers

Sweep a 1 mH primary and 4 mH secondary with coupling 0.97 and a 47 Ω load. The CSV gives complex secondary voltage gain and primary input impedance. The same command accepts `ideal` with a signed secondary-to-primary turns ratio. [Examples, limits and verification](docs/coupled-transformers.md)

```sh
cargo run --release --locked -p electra-ac --bin electra-transformer -- coupled 1 100000000 101 0.001 0.004 0.97 47
```

## Semiconductor models

`electra_circuit::semiconductor` has typed diode, Gummel–Poon, level 1 MOSFET and power MOSFET models with their conductances and charges over temperature, and the reverse recovery and gate charge figures of a data sheet. They are compared with ngspice 42. [Models, limits and comparison](docs/semiconductor-models.md)

`electra_circuit::nonlinear` connects these models to the nodes of a parsed deck and solves DC bias and transfer curves by Newton's method, the response to small signals over frequency (`small_signal`), and transients with the charges of the devices and a limited error per step (`transient`). Use `parse_nonlinear` for the supported diode, BJT and MOSFET model and instance cards. Coupled inductors require a positive semidefinite coupling matrix. [Method, comparison and speed](docs/nonlinear-dc.md)

`electra_circuit::tolerance::Study` runs seeded Monte Carlo, corner, extreme-value and sensitivity analyses of the DC values of these circuits. [Tolerance analysis](docs/circuit-tolerance.md)

## Conductor and dielectric loss

The library gives the exact skin effect of round wires and tubes, the eddy-current loss of a wire in a transverse field, a causal dielectric loss tangent, and coaxial cables and capacitors built from them. [Equations, limits and verification](docs/conductor-loss.md)

Windings of round wire, foil and litz wire have their resistance and leakage over frequency, cores their loss for any flux waveform. Inductors and transformers combine both with winding capacitance. [Models, limits and verification](docs/winding-loss.md)

## Packages and ownership

| Package | Responsibility |
| --- | --- |
| `electra-network` | Generic two-terminal stamps with fixed-end elimination, ordered relaxation sweeps, anchored linear-network solving and conservation diagnostics. The stamp and sweep monomorphize for the caller’s scalar and storage iterator. |
| `electra-va` | Standalone safe Rust Verilog-A frontend and dual-number arithmetic. |
| `electra-va-circuit` | Workspace-only `VaCompactPlugin` adapter for Circuit. |
| `electra-circuit` | Electrical netlist parsing, SI conventions, independent source constraints, branch currents, DC, AC, transient and periodic analysis and the `electra` binary. |
| `electra-ac` | RC ladder, thermal-noise, capacitor-bank, transformer, lossy conductor and line models with streaming AC sweeps, Touchstone transforms and MEMS ports. CLI entry points are `electra-rc`, `electra-pdn` and `electra-transformer`. |
| `electra-board` | Placement, routing, design rules, KiCad import, export and DRC. |
| `electra-board-field` | Trace, rail, thermal and electromagnetic models tied to board geometry. |
| `electra-graph` | Order of dependencies, [delay graphs](docs/graphs.md) with shared paths, and causal graphs (DAG, MAG, PAG). Not published yet. |
| `electra-logic` | [Event-driven simulation](docs/digital-logic.md) of gates, flip-flops and state machines. Not published yet. |
| `electra-quantum` | [Quantum gate circuits](docs/quantum-gates.md), their schedules, and noise from qubit lifetimes. Not published yet. |
| `electra-schematic` | Schematic connectivity, KiCad interchange and native editing. |
| `electra-review` | Evidence and design findings for schematic, switching and board workflows. |

The workspace crates use Aequitas for dimensional arithmetic. For example, a node voltage multiplied by a branch current produces a value of type `Power`, and a voltage-valued current tolerance fails compilation. The current toolchain floor is Rust 1.95. With dependencies cached, the workspace builds offline. The locked graph has no third-party direct dependencies and two inherited third-party package versions (`libm` and `typenum`) through Aequitas/Eunomia. See the [architecture and dependency policy](docs/architecture.md).

[PSP103 verification](docs/osdi-evaluation.md#4-psp103-qualification) covers a native reduced model, four ngspice-47 circuit decks and an optional external OSDI comparison. Electra loads no model binaries. For RF calibration, `Touchstone2P::extract_fixtures` requires a thru and separate short, open and matched load observations on both sides, starting at DC. See the [sampling conditions and replay](gap_audit.md#rf-qualification).

The native editors and the Métis and Iris integration probes have separate qualification paths. Electra supplies typed electrical data and selection identities to both. The [design evidence](docs/design-evidence.md) connects competitor features and current research to release fixtures.

## Development

```sh
cargo fmt --all -- --check
cargo clippy --locked --offline --workspace --all-targets --all-features -- -D warnings
cargo test --locked --offline --workspace
cargo doc --locked --offline --workspace --no-deps
python3 scripts/check-dependencies.py
```

The [backlog](backlog.md) defines the releases and dependencies. The [release checklist](docs/checklist.md) tracks acceptance evidence, including what is still open in 0.1. The [consumer integration patches](integrations/README.md) adapt the first two shared kernels at their original call sites.
