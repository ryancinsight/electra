# Compact-Model Plugin Surface Evaluation (OSDI 0.5 / CMC Models)

**Issue**: `ryancinsight/electra#273`  
**Status**: Phase 1 evaluation & architecture decision  
**Scope**: Evaluate compact-model delivery surfaces for `electra-circuit` under Electra's architectural invariants (pure-Rust default build, `aequitas`-typed physical boundaries, zero external direct dependencies, no `dlopen` in default builds), specify the exact solver contracts a loaded model must satisfy, and select the first CMC model target and acceptance deck.

---

## 1. Architectural Constraints

Electra enforces strict boundaries across its workspace (verified in CI by `scripts/check-dependencies.py` and `docs/architecture.md`):

1. **Pure-Rust default build with zero external direct dependencies**: `electra-circuit` depends only on sibling Atlas crates (`aequitas`, `athena-core`, `electra-ac`, `electra-network`, `horae-time`, `proteus-mat`, `tyche-core`). No `libc`, `libloading`, `cc`, or `bindgen` in the default feature graph.
2. **No `dlopen` in default builds**: Arbitrary native shared-library loading (`.osdi` / `.so` / `.dll` / `.dylib`) violates memory safety, reproducibility, and sandbox assumptions for default consumers.
3. **Typed physical boundaries**: Model parameters, operating-point biases, temperatures (`ThermodynamicTemperature`), currents (`ElectricCurrent`), voltages (`ElectricPotential`), and charges use `aequitas` SI quantities.
4. **Unified nonlinear solver infrastructure**: Every device model in `electra-circuit` participates simultaneously in:
   - DC operating point & DC sweep (`solve.rs`, continuation & junction limiting),
   - Small-signal AC, `.TF`, `.SENS`, `.PZ`, and adjoint `.NOISE` (`ac.rs`, `pz.rs`, `noise.rs`, `tf_sens_disto.rs`),
   - TR-BDF2 adaptive transient & Shooting-Newton PSS (`tran.rs`),
   - Single-tone & two-tone Harmonic Balance (`hb.rs`),
   - Volterra-series small-signal `.DISTO` (`tf_sens_disto.rs`).

---

## 2. Candidate Compact-Model Surfaces

| Option | Mechanism | Default-build safety | PDK / vendor coverage | Maintenance & perf |
| :--- | :--- | :--- | :--- | :--- |
| **A. Dynamic OSDI 0.5 `.osdi` (`dlopen`)** | Load OpenVAF-compiled shared objects via C ABI at runtime | Fails default-build invariant (`unsafe` FFI + `dlopen`) | Broadest (any Verilog-A compiled by OpenVAF) | High FFI & ABI-versioning overhead; requires explicit `--trust-osdi` opt-in |
| **B. Static C-ABI OSDI 0.5 linked in** | Link pre-compiled C/LLVM static libraries (`psp103.a`, `bsimcmg.a`) | Violates pure-Rust default build; cross-compilation matrix fragility | Good for fixed CMC list | Hard to audit; breaks `cargo package` / pure-Rust CI |
| **C. Pure-Rust `CompactModel` trait + optional out-of-tree `electra-osdi` host crate** | (1) Native Rust CMC models implementing a public `CompactModel` trait in `electra-circuit`; (2) Optional separate crate/feature (`electra-osdi`, outside default workspace build) bridging OSDI 0.5 `OsdiDescriptor` into `CompactModel` behind an explicit trust gate | **100% pure Rust & zero `dlopen` in default build** | Native CMC models in-tree + arbitrary OpenVAF `.osdi` plugins via opt-in bridge | Clean separation of concerns; zero cost to default builds |

### Decision: **Option C (Two-Tier Surface)**

1. **Tier 1 (Default build, pure Rust)**: Promote the internal `analysis::mna::nonlinear::device::Model<N>` contract into a documented, versioned pure-Rust compact-model surface (`CompactModel`) supporting:
   - Compiled-in pure-Rust models (`DiodeModel`, `Bipolar`, Level-1 `Mosfet`, `EkvMosfet`, `PowerMosfet` / `VDMOS`, and upcoming CMC models such as `Psp103`),
   - Static ahead-of-time Rust code generation from Verilog-A / OpenVAF MIR (aligning with `#178`), yielding safe, inlinable, SIMD-friendly Rust code with zero `unsafe` FFI.
2. **Tier 2 (Opt-in plugin bridge, outside default build)**: An optional companion crate (`electra-osdi`, gated behind an explicit `unsafe` trust constructor `OsdiLibrary::load_trusted(path)`) implementing `CompactModel` over the OSDI 0.5 C descriptor (`OsdiDescriptor` v0.5: `setup_model`, `setup_instance`, `eval`, `load_resist`, `load_react`, `load_noise`, `load_spice_rhs_tran`). This allows PDK users to load vendor `.osdi` binaries without compromising Electra's pure-Rust default guarantee.

---

## 3. Mandatory Solver Contracts for Any Compact Model

To join all Electra analyses without silent accuracy loss or solver instability, every compact model (native Rust or OSDI-bridged) must satisfy six contracts:

### 3.1 Resistive Load Contract (`load(v) -> Option<Load<N>>`)
- Inputs: terminal voltage vector `v: [f64; N]` (including internal collapsed/uncollapsed nodes such as `d'`, `s'`, `g'`, `b'`).
- Outputs: terminal currents `i[r]` (passive sign convention: positive current enters terminal `r`, satisfying KCL `sum_r i[r] == 0`) and exact analytical conductance Jacobian `slope[r][c] = d(i[r])/d(v[c])` (row sums and column sums zero when floating).
- Must return `None` on non-finite intermediate values so Newton damping can halve the step cleanly.
- Must respect `GMIN` shunting (`shunted(v, leakage)`) across blocking junctions.

### 3.2 Charge-Conserving Reactive Contract (`stored(v) -> Option<Stored<N>>`)
- Outputs: terminal charges `charge[r]` (`sum_r charge[r] == 0`), exact analytical capacitance Jacobian `slope[r][c] = d(charge[r])/d(v[c])`, and floating-point rounding floor `grain[r]` for TR-BDF2 local truncation error control.
- **Charge conservation is mandatory**: Electra's TR-BDF2 integrator (`tran.rs`) integrates terminal charges `Q(v)` directly rather than `C(v) dV/dt`. OSDI 0.5 models expose `eval(..., CALC_REACT_LIM_RHS | CALC_REACT_JACOBIAN)` which directly provides `Q` and `dQ/dV`, mapping cleanly onto `Stored<N>`.
- Models with `uncharged` capacitance parameters must be flagged explicitly (matching `NonlinearDeck::charged()`), failing closed for `.tran` and `.ac` rather than silently dropping reactance.

### 3.3 Initialization & Voltage-Limiting Contract (`start()`, `limit(new, old)`, `runaway_junction`)
- `start()` provides a safe initial terminal bias vector (avoiding zero-division or exponential overflow at Newton iteration 0).
- `limit(new, old)` applies SPICE-compatible junction/channel limiting (`pnjlim`, `fetlim`) during Newton iterations. For OSDI 0.5, this maps to `EVAL_RET_FLAG_LIM` and `state` vectors managed by the host.
- `runaway_junction(v)` flags zero-`RS` forward-biased junctions exceeding numerical clamping limits.

### 3.4 Temperature & Physical Constants Contract
- Every model accepts `ThermodynamicTemperature` (ambient `T` and model reference `TNOM`, default `300.15 K = 27 °C`).
- `electra-circuit` uses CODATA 2018 constants via `aequitas`; ngspice-42..47 oracle comparisons reconcile `k/q` via the documented temperature scaling factor in `tests/ngspice/mod.rs` and `tests/ngspice_conformance.rs`.

### 3.5 Noise Contract (`NoiseGenerator`)
- Models expose bias-dependent spectral density contributors at the converged DC operating point:
  - White thermal & shot noise (`4 k T g`, `2 q |I|`) between terminal pairs `(a, b)`,
  - Flicker (`1/f`) noise parameters `(KF, AF)` scaled by device geometry (`W`, `L`, `C_ox`),
  - Correlated noise pairs (supported by OSDI 0.5 `noise_sources` table) via complex cross-correlation stamping into the adjoint noise solver (`noise.rs`).

### 3.6 Smoothness Contract for HB, PSS, and `.DISTO`
- Harmonic Balance (`hb.rs`) and Volterra-series `.DISTO` (`tf_sens_disto.rs`) require continuous first derivatives `C^1` (for HB/PSS) and smooth second/third derivatives `C^3` around the DC operating point (for Volterra `HD2`/`HD3`/`DIM3`).
- Models with discontinuous regime switches (such as Level-1 Shichman-Hodges at `V_gs = V_th` or `V_ds = V_dsat`) are acceptable for DC/AC/transient, whereas RF/analog CMC targets must be `C^\infty` across all operating regions.

---

## 4. Phased Delivery Plan & First Model Target

### Phase 1 (Completed / Immediate)
1. **Evaluation & contracts documented** (this document).
2. **Conformance harness landed** (`crates/electra-circuit/tests/ngspice_conformance.rs`, `#176`): enforces the 2% relative / `1e-12` absolute pointwise bar against committed ngspice `.dat` oracles with explicit `ExpectedUnsupported` contracts.
3. **Near-term deck unlock (`VDMOS` `.model` bridge)**: `PowerMosfet` (`crates/electra-circuit/src/semiconductor/power.rs`) is already implemented and tested in Rust; wiring `.model ... VDMOS(...)` into `netlist/model.rs` and `netlist/nonlinear.rs` immediately unlocks 6 existing ngspice oracle decks (`clamp.cir`, `half-bridge.cir`, `source.cir`, `power-mosfet.cir`, `gate-charge.cir`, `reverse-channel.cir`).

### Phase 2 (First CMC Target: **PSP 103**)
- **Chosen first CMC model**: **PSP 103** (surface-potential compact MOSFET, Si2 CMC standard).
  - **Why PSP 103 over BSIM4 / BSIM-CMG for Increment 1**:
    1. **Board & RF relevance**: PSP 103 covers planar CMOS / RF / analog circuits cleanly, with exact surface-potential symmetry at `V_ds = 0` (critical for passive mixers, switches, and Volterra `.DISTO` / HB intermodulation tests where BSIM3/BSIM4 show `V_ds = 0` derivative kinks).
    2. **Charge conservation & noise**: Exact Ward-Dutton charge partitioning (`Q_g`, `Q_d`, `Q_s`, `Q_b`) and physics-based induced gate noise align directly with Electra's TR-BDF2 and adjoint noise solvers.
    3. **Pure-Rust implementation path**: PSP 103's core surface-potential solver (`sp_s`, `sp_d`) is compact, algebraic, and well-suited to pure-Rust implementation (`crates/electra-circuit/src/semiconductor/psp103.rs`) with `aequitas` parameter types, before adding the optional out-of-tree `electra-osdi` bridge for arbitrary vendor `.osdi` binaries.
- **Acceptance case**: An ngspice-47 reference deck (PSP 103 inverter + common-source amplifier) exercised through DC transfer, small-signal AC, and TR-BDF2 transient in `tests/ngspice_conformance.rs`, matching ngspice-47 within the established 2% relative / `1e-12` absolute pointwise tolerance bar.

---

## 5. Live `ngspice-47` Conformance Receipts (`#273`)

Verified against live `/opt/homebrew/bin/ngspice` (`ngspice-47`, compiled with KLU Direct Linear Solver; XSPICE code models in `/opt/homebrew/Cellar/libngspice/47/lib/ngspice/*.cm`; no `.osdi` binaries or `openvaf` bundled in the Homebrew bottle).

### 5.1 Built-in Model Availability in `ngspice-47`

| Model | SPICE `.model` Card | Built-in `ngspice-47` Status | Differential Verification |
| :--- | :--- | :--- | :--- |
| **BSIM3v3.3** | `NMOS`/`PMOS` `LEVEL=8` & `LEVEL=49` (`VERSION=3.3.0`) | **Supported natively** (`BSIM3` v3.3.0) | **Verified** (`bsim3-amp.cir`, `bsim3-inverter.cir`) |
| **VBIC** | `NPN`/`PNP` `LEVEL=4` (3/4-pin & 5-pin thermal `RTH`/`CTH`) | **Supported natively** (`vbic`) | **Verified** (`vbic-amp.cir`, `vbic-thermal.cir`) |
| **HICUM/L2** | `NPN`/`PNP` `LEVEL=8` (3/4-pin & 5-pin thermal `FLSH=1`) | **Supported natively** (`hicum2` v2.4.0) | **Verified** (`hicum-amp.cir`, `hicum-thermal.cir`) |
| **PSP 103** | `NMOS`/`PMOS` `LEVEL=103` | **Not built-in** (`Illegal value for level. Level must be < 99 (Setting Level to 1)`); requires OpenVAF `psp103.osdi` (absent in Homebrew bottle) | Pure-Rust `Psp103` unit/FD-Jacobian/KCL/charge tests pass (`tests/psp103_compact_model.rs`); live `.osdi` oracle pending `psp103.osdi` availability |

### 5.2 Discrepancies Discovered and Fixed via Live `ngspice-47` Testing

1. **BSIM3v3.3 (`src/semiconductor/bsim3.rs`, `src/netlist/model.rs`)**:
   - Unconditional `b3temp.c` `k1`/`k2` derivation from `gamma1`, `gamma2`, `vbx = phi - 7.7348e-4 * nch * xt^2`, and `vbm` whenever both `K1` and `K2` are omitted, and unconditional `vth0 = vfb + phi + k1 * sqrt(phi)` when `VTH0` is omitted (fixed >30% DC `V(out)` and >1400% subthreshold `I(VDD)` errors).
   - Removed spurious `(1 + wvcox_rds * abulk)` multiplier from `VACLM` (`cclm`) to match `b3ld.c` (`Id` saturation error dropped from `-0.26%` to `<0.0001%`).
   - Implemented `b3set.c` default fringing (`CF = 2 * EPS_OX / pi * ln(1 + 4e-7 / tox)`) and overlap (`CGSO`/`CGDO = dlc * Cox` or `0.6 * xj * Cox`) capacitances when omitted on `.model` cards, plus `VgsteffCV`, `AbulkCV = Abulk0 * (1 + (1e-7 / LeffCV)^0.6)`, and `CAPMOD=3` charge-thickness (`Coxeff`, Debye accumulation/depletion centroid using `Vfbeff - Vfbzb <= 0`, zero-bias `k1 * sqrt(phi)` in `Xdc_inv`, and `MOIN=15` `DeltaPhi`; reduced `bsim3-amp` AC worst error from `5.91%` / `1.25e-3` to `0.052%` / `6.70e-5`, passing strict `1e-12` floor).
   - Fixed `Bsim3::limit` to preserve bit-exact `new` when no limiting fires (fixing a 1-ULP rounding mismatch `Vs + (Vd - Vs) != Vd` that prevented Newton convergence when `Vs != 0`, e.g., reverse-mode `Vds < 0`).
2. **VBIC (`src/semiconductor/vbic.rs`)**:
   - Fixed Kull quasi-saturation epilayer velocity-saturation `HRCF` equation to exact VBIC 1.1.5 `V_o_eff = V_o + 0.5 * sqrt(vrci^2 + 0.01) / HRCF` inside the denominator (reduced `VO=1.0 HRCF=2.0` error from `+4.84%` to `<0.1%` and restored monotone `I_epi <= I_ohm` across `HRCF = 0..5`).
3. **HICUM/L2 (`src/semiconductor/hicum.rs`, `src/netlist/model.rs`)**:
   - Aligned default parameters `ZCI = 0.4`, `ZCX = 0.4`, `CJEI0 = 1e-20`, `CJCI0 = 1e-20`, and `T0 = 0.0` with HICUM/L2 v2.4.0 (`ngspice-47`).
   - Updated `hicum_depletion` to exact HICUM/L2 `QJMODF` thermal-voltage smoothing (`sqrt(1.921812) * Vt`) without subtracting `q0`, added `V_d(T)`/`C_j0(T)` depletion temperature scaling and `mg = 3.0` diode saturation-current temperature scaling (fixing `TEMP=85°C` error from `-3.41%` to `<0.5%` and dropping `hicum-thermal` DC error from `0.128%` to `0.019%`), and updated the `Q_p`/`Q_pT` smooth floor radius to `sqrt(1.921812) * 0.05 * Q_p0`.
   - Added `FLSH` power-mode support (`FLSH=1` core transfer + avalanche power matching `ngspice-47`, `FLSH=2` full branch + series-resistor power, `FLSH=0` disabled; reduced 5-pin `V(dt)` error from `234.6%` to `0.019%`).
   - Added charge-conserving `ALIT` (`0.333` default) quasi-static excess-phase charge (`-ALIT * Q_f` across `(ci, ei)`), reducing high-frequency 562 MHz `AC Vr(out)` error by 12× (`6.46 mV` -> `0.53 mV`).

### 5.3 Committed Oracle Decks & Worst-Case Pointwise Error (`tests/ngspice_conformance.rs`)

All 6 decks (15 committed `.dat` oracle tables, 1,532 pointwise comparisons with per-column voltage/current floors, plus 7 BSIM3 `CAPMOD=3` C-V regime points and 14 extended OP corners across `MOBMOD=2/3`, `TEMP=85°C`, reverse mode `Vds < 0`, VBIC PNP / `HRCF` / `AVC1` / `ISP`, and HICUM Kirk saturation) run unmodified in both `ngspice-47` and `electra-circuit` and pass the `2%` relative pointwise bar:

| Deck | Model | Analysis | Points | Worst Rel. Error | Worst Abs. Error |
| :--- | :--- | :--- | ---: | ---: | ---: |
| `examples/semiconductor/bsim3-amp.cir` | BSIM3v3.3 (`LEVEL=8`) | DC OP | 2 | `0.00003%` | `3.82e-8` |
| `examples/semiconductor/bsim3-amp.cir` | BSIM3v3.3 (`LEVEL=8`) | DC Sweep | 74 | `0.00012%` | `6.93e-8` |
| `examples/semiconductor/bsim3-amp.cir` | BSIM3v3.3 (`LEVEL=8`) | AC (100 kHz–10 GHz) | 84 | `0.0515%` (`1e-12` floor) | `6.70e-5` |
| `examples/semiconductor/bsim3-amp.cir` | BSIM3v3.3 (`LEVEL=8`) | TR-BDF2 TRAN | 153 | `0.0138%` (`VDD` `1e-6` floor) | `2.18e-5` |
| `examples/semiconductor/bsim3-inverter.cir` | BSIM3v3.3 (`LEVEL=49`) | DC OP | 2 | `0.00000%` | `2.32e-13` |
| `examples/semiconductor/bsim3-inverter.cir` | BSIM3v3.3 (`LEVEL=49`) | DC Sweep | 74 | `0.00078%` | `2.52e-7` |
| `examples/semiconductor/bsim3-inverter.cir` | BSIM3v3.3 (`LEVEL=49`) | TR-BDF2 TRAN | 243 | `0.8587%` (`VDD` `5e-6` floor) | `5.34e-4` |
| `examples/semiconductor/vbic-amp.cir` | VBIC (`LEVEL=4`, 4-pin) | DC OP | 4 | `0.0021%` | `6.26e-6` |
| `examples/semiconductor/vbic-amp.cir` | VBIC (`LEVEL=4`, 4-pin) | DC Sweep | 124 | `0.0041%` | `1.04e-5` |
| `examples/semiconductor/vbic-amp.cir` | VBIC (`LEVEL=4`, 4-pin) | AC (10 kHz–1 GHz) | 42 | `0.0023%` | `4.64e-5` |
| `examples/semiconductor/vbic-amp.cir` | VBIC (`LEVEL=4`, 4-pin) | TR-BDF2 TRAN | 183 | `0.0129%` (`VCC` `1e-6` floor) | `5.55e-5` |
| `examples/semiconductor/vbic-thermal.cir` | VBIC (`LEVEL=4`, 5-pin) | DC Sweep (`V(out)`,`V(dt)`,`I(VCC)`) | 45 | `0.0166%` | `5.15e-4` |
| `examples/semiconductor/vbic-thermal.cir` | VBIC (`LEVEL=4`, 5-pin) | TR-BDF2 Thermal TRAN | 102 | `0.0178%` | `7.33e-4` |
| `examples/semiconductor/hicum-amp.cir` | HICUM/L2 (`LEVEL=8`, 4-pin) | DC OP | 4 | `0.0026%` | `7.20e-6` |
| `examples/semiconductor/hicum-amp.cir` | HICUM/L2 (`LEVEL=8`, 4-pin) | DC Sweep | 124 | `0.0086%` | `1.09e-4` |
| `examples/semiconductor/hicum-amp.cir` | HICUM/L2 (`LEVEL=8`, 4-pin) | AC (10 kHz–1 GHz) | 42 | `0.08%` of `\|V\|` (`2.11%` at `Vr=0.025` zero crossing) | `1.18e-3` |
| `examples/semiconductor/hicum-amp.cir` | HICUM/L2 (`LEVEL=8`, 4-pin) | TR-BDF2 TRAN | 183 | `0.0210%` (`VCC` `1e-6` floor) | `7.03e-5` |
| `examples/semiconductor/hicum-thermal.cir` | HICUM/L2 (`LEVEL=8`, 5-pin) | DC Sweep (`V(out)`,`V(dt)`,`I(VCC)`) | 45 | `0.0189%` | `2.35e-4` |
| `examples/semiconductor/hicum-thermal.cir` | HICUM/L2 (`LEVEL=8`, 5-pin) | TR-BDF2 Thermal TRAN | 102 | `0.0195%` | `3.10e-4` |

---

## 6. Architecture Decision Update (`#433`)

Electra drops the `unsafe` OSDI 0.5 C-ABI dynamic host (`dlopen` / `electra-osdi`) and external OpenVAF production compilation path in favor of a 100% pure-Rust, zero-external-dependency two-track architecture:

- **Track A — Native Pure-Rust CMC Models + Golden Equation Verification**: Implement industry-standard compact models (BSIM3v3.3, VBIC, HICUM/L2, PSP 103, and future CMC targets) directly in pure Rust inside `electra-circuit` with `aequitas`-typed physical interfaces, analytical Jacobians, charge-conserving reactive stamps, and golden equation / `ngspice` differential verification.
- **Track B — Standalone Pure-Rust Verilog-A Compiler (`crates/electra-va/`)**: Build an in-tree pure-Rust Verilog-A front-end, automatic-differentiation IR, and Rust code generator (`crates/electra-va/`) enforcing `dependencies = {}`, `#![forbid(unsafe_code)]`, and `#![deny(missing_docs)]` so custom and foundry Verilog-A compact models compile ahead-of-time into safe, auditable Rust implementing Electra's solver contracts without C-ABI FFI or runtime shared-object loading.

