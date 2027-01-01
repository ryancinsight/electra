# Verilog-A Model Support: Scoping and Evaluation (#178)

This document evaluates Verilog-A (LRM 2.4) compact-model support for `electra-circuit`,
proposes a concrete language subset, compares execution architectures under Electra's
engineering invariants, and specifies the first-model target set. This is a scoping and
evaluation deliverable; no Verilog-A compiler or runtime is implemented here.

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
  `BurstTiming`, `GainBlankingStage`, or a `Block` of `electra-logic`, which is not coupled to
  the analog solver yet).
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
