# Verilog-A Model Support: Scoping and Evaluation (#178)

This document evaluates Verilog-A (LRM 2.4) compact-model support for `electra-circuit`,
proposes a concrete language subset, compares execution architectures under Electra's
engineering invariants, and specifies the first-model target set. Sections 1–5 record the original scope. [Section 6](#6-voltage-only-execution) records the current VM and solver contract under #433.

## 1. Architectural Constraints

Any analog behavioral or compact-model surface in Electra must satisfy five repository
invariants:

1. **Pure Rust, `#![forbid(unsafe_code)]`**: no C/C++ FFI, no dynamic `dlopen`, and no
   W^X runtime JIT assembly emission in the default workspace.
2. **Zero new external direct dependencies**: workspace crates depend only on `std` and
   Atlas providers (`aequitas`, `athena-core`, `eunomia`, `horae-time`, `proteus-mat`,
   `tyche-core`).
3. **Aequitas SI boundaries**: terminal potentials, branch currents, charges, noise
   spectral densities, temperatures, and model parameters cross crate boundaries as typed
   SI quantities.
4. **Exact analytical derivatives across all analyses**: Electra's nonlinear solvers require
   exact conductances `∂I/∂V` and capacitances `∂Q/∂V` for Newton DC/OP, small-signal AC,
   TR-BDF2 transient (with exact charge/flux conservation), Shooting-Newton PSS + Floquet,
   Harmonic Balance, and adjoint `.noise` / `.pz` / sizing optimization.
5. **No code copying from proprietary/source-available tools**: architectural lessons may
   be informed by published specifications (Verilog-A LRM 2.4, OSDI 0.5) and empirical
   benchmarks, implemented clean-room.

## 2. Execution Architecture Trade-Off

| Option | Runtime Perf | `#![forbid(unsafe_code)]` | Deck-time `.va` Loading | Fit with Electra |
| --- | --- | --- | --- | --- |
| **A. Ahead-of-Time (AOT) `.va` → Rust codegen** | Native monomorphized Rust (matches hand-written EKV/Gummel–Poon) | Full compliance | No (build-time / crate catalog) | **Primary recommendation** for compact-model catalog (diode/BJT/MOSFET/piezo) |
| **B. Pure-Rust SSA IR + forward-AD bytecode VM** | ~5–15× slower than native Rust, zero FFI | Full compliance | Yes (runtime `.hdl` / `.va` loading) | **Secondary option** if user-supplied runtime `.va` files are chartered; directly extends `netlist/behavioral.rs` |
| **C. Runtime W^X JIT (`x86_64`/`aarch64`)** | Near-native | **Incompatible** (`mmap`/`mprotect` + transmute require `unsafe`) | Yes | **Rejected** under `#![forbid(unsafe_code)]` |
| **D. Dynamic `.osdi` / C shared-library plugins** | Native C | **Incompatible** (`dlopen`/FFI require `unsafe`) | Yes | Out of default build; tracked separately in `#273` |

### Recommendation

Adopt a **two-layer pure-Rust design** centered on a single **Forward-AD SSA IR**:

1. **Core product path (AOT → Rust)**: compile curated Verilog-A compact models at build
   or authoring time into pure-Rust device types implementing Electra's MNA stamp traits
   (exact DC residual + Jacobian, charge `Q(v)` + transcapacitance `∂Q/∂v`, small-signal
   noise PSDs, and `aequitas`-typed parameter structs). This gives zero runtime overhead,
   static monomorphization, and compile-time verification.
2. **Optional future runtime path (SSA Bytecode VM)**: if a concrete user requires loading
   uncompiled `.va` files at deck parse time, execute the *same* Forward-AD SSA IR through
   a safe stack/register VM modeled on `crates/electra-circuit/src/netlist/behavioral.rs`
   (already proven on `B` sources with exact forward-mode derivatives).

## 3. Proposed Verilog-A LRM 2.4 Subset

### Included in Subset v1 (Analog Continuous-Time Compact Models)

- **Module & port declarations**: `module`, `endmodule`, `inout`, `electrical` discipline
  (potential `V` in volts, flow `I` in amperes), internal nodes, named branches.
- **Parameters & constants**: `parameter real` with `from [lo:hi]` / `exclude` range
  guards, `localparam`, `$temperature`, `$vt` / `$vt(T)` (using CODATA 2018 `k/q` via
  `aequitas`).
- **Access & contribution statements**:
  - `V(a)`, `V(a, b)` potential access; `I(a, b)` branch current access (voltage-defined
    branches).
  - `I(a, b) <+ expr;` current contribution (KCL stamp).
  - `V(a, b) <+ expr;` voltage contribution (MNA branch stamp).
  - `I(a, b) <+ ddt(Q_expr);` charge-conserving dynamic contribution (splits statically
    into `Q_expr` and its exact `∂Q/∂V` transcapacitance matrix for TR-BDF2, AC, PSS, and
    HB — never finite-differenced).
- **Math & convergence primitives**: `+ - * /`, `pow`, `abs`, `sqrt`, `exp`, `ln`, `log`,
  `sin`, `cos`, `tan`, `tanh`, `sinh`, `cosh`, `atan`, `min`, `max`, `hypot`, `limexp()`,
  and `$limit(V(a,b), "pnjlim", ...)` mapped onto Electra's Newton damping contract.
- **Small-signal noise primitives**: `white_noise(pwr [, "name"])` and
  `flicker_noise(pwr, exp [, "name"])` mapped directly into Electra's adjoint `.noise`
  engine (`analysis/mna/nonlinear/noise.rs`).
- **Control flow**: `if / else` over static parameters or branch voltages (producing
  piecewise smooth derivatives; non-smooth switches emit a diagnostic warning).

### Explicitly Excluded from Subset v1

- **Event-driven mixed-signal constructs**: `@(cross(...))`, `@(timer(...))`,
  `@(initial_step)` / `@(final_step)` state mutations, `transition()`, `slew()`, and
  digital co-simulation hooks. Control logic is written in typed Rust (`SwitchedCircuit`,
  `BurstTiming`, `GainBlankingStage`, or a `Block` of `electra-logic`
  in a `Mixed` run).
- **Frequency-domain / filter operators**: `laplace_nd`, `laplace_zp`, `zi_*`, `absdelay`
  (covered natively by `electra-ac::vector_fit` rational state-space subcircuits).
- **External tables & file I/O**: `$table_model`, `$fopen`, `$strobe`, hierarchical module
  instantiation inside `.va` files.
- **Non-electrical disciplines beyond mechanical/thermal scalars**: multi-physics
  piezo/MEMS ports map through typed electrical-equivalent branches (matching `mems.rs`
  and `piezo/bender.rs`).

## 4. First-Model Target Set and Acceptance Criteria

Any future implementation increment chartered from this evaluation should validate the
pipeline end-to-end against three progressively richer models before admitting PDK-class
MOSFETs:

1. **Target 1 — Parameterized Thermal Resistor (`va_resistor`)**:
   - Exercises `parameter real` bounds, `$temperature`, `V(p,n)` access, `I(p,n) <+ ...`,
     and `white_noise(4 * `P_K * $temperature / R_eff, "thermal")`.
   - Acceptance: exact machine-precision agreement (`< 1e-12` relative) with Electra's
     native resistor across DC OP, AC, temperature sweep, and `.noise`.
2. **Target 2 — Charge-Conserving Exponential Junction Diode (`va_diode`)**:
   - Exercises `limexp()`, `$vt`, `ddt(Q_j(V))`, series resistance internal node, and
     `white_noise` / `flicker_noise`.
   - Acceptance: agrees with Electra's native `Diode` model and ngspice within `1e-5 V`
     across forward/reverse DC sweeps, small-signal AC capacitance, TR-BDF2 transient
     switching, and single-tone Harmonic Balance.
3. **Target 3 — Nonlinear Electromechanical / Piezo Storage Element (`va_piezo_cell`)**:
   - Exercises coupled internal mechanical node, `ddt()` flux/charge storage, and smooth
     nonlinear stiffness/capacitance (`Q(V)`).
   - Acceptance: matches Electra's `electra-circuit::mems` / `piezo` analytical resonance
     and charge conservation (`Q_total` exact across TR-BDF2 steps) within `1e-6` relative.

*(Note: the independent benchmark's event-driven charge-pump PLL target requires
`@(cross)`/`@(timer)` mixed-signal events and is deferred rather than included
in Subset v1.)*

## 5. Disposition Summary

- Native pure-Rust compact models (`EkvMosfet` `LEVEL=55`, Gummel–Poon BJT, Level-1 MOS,
  `PowerMosfet`, `semiconductor/{fet_families,bipolar_hybrid}.rs`, and `BehavioralExpr`)
  already cover Electra's board, power-stage, cryo-CMOS, and MEMS/PMUT workflows.
- When a concrete PDK or vendor compact model requires Verilog-A ingestion, this document
  establishes **Forward-AD SSA IR → AOT Rust codegen** over **Subset v1** and the
  three-model target ladder above as the chartered implementation path. Compact-model
  plugin / OSDI 0.5 evaluation remains tracked separately in `#273`.


## 6. Voltage-only execution

The first implementation of Track B in [#433](https://github.com/ryancinsight/electra/issues/433)
uses the safe Rust interpreter (option B). AOT generation remains a separate phase.
The plugin exposes exactly the external terminals, internal nodes and optional ground
of a single immutable instance. The VM returns I, Q, ∂I/∂V and ∂Q/∂V together.
On a domain or shape error, `eval_into` empties all four buffers and keeps their capacity.
When the solver clock is unavailable the instance rejects executable `$abstime`
at construction. Existing time-independent sources and `ddt` stores still work.

### Storage and identity

Allocating fresh banks on each Newton step repeated work even for identical bias.
A shared mutex would also serialize independent solves. Each thread now reuses the
following vector capacities, resetting registers, locals, loop counts and accumulators
before each evaluation. Reentrant evaluation falls back to private scratch.

| Storage | Retention per thread |
| --- | ---: |
| Eight fixed widths, 128 KiB each | 1 MiB |
| Dynamic derivatives for more than 16 nodes | 1 MiB |
| Scalar noise banks | 128 KiB |
| Last bias and its four results | 1 MiB |

These are vector capacity limits after a call. They exclude caller-owned output,
thread-local headers, one weak ownership control block and permanent labels (#553).
A larger model can execute and then release its scratch. The dynamic path stamps
directly into the caller's two square matrices.

Load and stored charge can share the last result only if the immutable instance
and **every** voltage bit match. The weak pointer prevents address reuse after drop.
The key distinguishes signed zeros because `atan2(±0,−1)` gives opposite phases.
A miss invalidates the key before evaluating and only success installs a new key.
The solver copies values into owned output, so callers can mutate it safely.
Temperature-dependent noise has a separate path and replays initialization even
at the adjacent representable temperature.

### Numerical and noise contracts

Quotient and angle tangents share the determinant `dx*y − x*dy`. Binary exponent
alignment keeps both products in range. Compensating the subtracted product with
its fused multiply-add residual preserves exact cancellation of proportional
inputs. The denominator is y² for division or x²+y² for angle, with the larger
coordinate factored out in the latter case. At the origin an active direction
in `hypot` gives a cusp. Checked evaluation rejects it. Constant zero is valid.

Use `CompactModelPlugin::try_noise_sources` in fallible code. An empty vector
inside `Some` is a valid silent device. `None` fails the sweep. The existing
vector-only hook retains its historical empty-vector convention for direct callers.
The prepublication IR represents linear noise gain as `Op::ScaleNoise` so a zero
gain cannot conceal a negative source density. Apply gain twice to the density
to avoid premature squaring. Unlike exponents from one repeated flicker declaration
cannot be summed into a single power law and fail evaluation. The solver checks
finite accumulated output and combines trapezoidal root areas with `hypot`.

### Reproduction

Run from the repository root on a clean checkout. Use Python 3.11 or later.

```sh
python3 scripts/verify-va-directions.py
cargo nextest run --locked --release --profile ci -p electra-va -p electra-circuit -p electra-va-circuit
cargo package --locked -p electra-va -p electra-circuit -p electra-va-circuit
python3 scripts/qualify-va.py --archives target/package
```

Pass `--baseline /path/to/checkout` to compare the same consumer with an older
tree. The script uses separate build directories. It checks archive revision and
binds the private adapter to the same staged VA and Circuit archives as the consumer. Registry consumer
verification remains a release gate. The metered run counts 1,000 calls after
warmup. The normal allocator run reports the median of nine 10,000-call batches.
The external probe owns the tracing and allocation dependencies. The production
VA crate has no dependencies.

## 7. Parameter expressions

The declared destination type applies **after** evaluation. For example,
`1.0+(1/2)` is 1.0, and `1.0+(1.0/2)` is 1.5. See
[Verilog-AMS 2023 §4.2.1.3](https://accellera.org/images/downloads/standards/v-ams/VAMS-LRM-2023.pdf#page=66).
The supported integer domain follows the VM's signed 64-bit wrapping
operations. Division truncates toward zero. Division by zero and nonfinite
results fail when reached. An integer assignment from real requires an exact
integer in [−2⁶³, 2⁶³). Range comparisons retain integer endpoints so that
adjacent integers beyond 2⁵³ can still be distinguished.

Folding everything into binary64 loses both the operation type and the low
bits of large integers. The compiler retains source expressions alongside
the evaluated values in unpublished IR. The default path uses those cached
values. With overrides, resolve aliases to declaration IDs first, rejecting
duplicates and writes to locals. Replay in declaration order. Before each
step all numeric dependencies therefore have their effective values and
the instance can recompute its own bounds. Only caller-supplied parameters
set `$param_given`. Bias evaluation never replays these expressions.

[Public regressions](../crates/electra-va/tests/parameter_expressions.rs)
compare inline contributions and defaults, including signed zero at the
atan2 branch cut. The [external consumer](../scripts/va-probe.rs) checks
terminal currents after repeated instantiation on both VM paths.
