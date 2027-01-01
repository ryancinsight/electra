# Native compact models and external verification

[Decision #433](https://github.com/ryancinsight/electra/issues/433) supersedes the original plugin evaluation in #273. Production models use safe Rust. [Qualification](#4-psp103-qualification) uses a separate reference process.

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

## 2. Decision

Keep native implementations behind the existing CompactModel and CompactModelPlugin contracts. A dynamic C ABI host introduces unsafe loading of arbitrary code and ABI stability risks. Static linking introduces a platform-specific build toolchain for consumers. Neither is part of the product. A separate Verilog-A compiler remains a development track. Only an operator who trusts a specific OSDI library should execute the optional ngspice scripts.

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

## 4. PSP103 qualification

### Reproduction

Use [PSP 103.6](https://www.cea.fr/cea-tech/leti/pspsupport/Documents/psp103p6_summary.pdf) and [ngspice-47 with OSDI](https://ngspice.sourceforge.io/osdi.html). Build [OpenVAF-R](https://github.com/arpadbuermen/OpenVAF/tree/eef7265f3cfa092cbe7afeaa7f9c5f464319a4cb) with LLVM 22 using `cargo +1.97.0 build --locked --release --features llvm22 -p openvaf-driver`. Compile [VA-Models 103.6.0](https://github.com/dwarning/VA-Models/tree/11f5d3aec8e518b438de7276fbc7e24f712c95ad/code/psp103/vacode103p6) including its adjacent headers. This macOS arm64 run produced SHA-256 `591f6e991394cb1d2de984b60e53af77324e4d0f1334c014aa20f0e43dc098b7`. Other builds can differ. No library ships with Electra.

```sh
openvaf-r "$VA_MODELS/code/psp103/vacode103p6/psp103.va" -o "$TMPDIR/psp6.osdi"
python3 -B scripts/psp103/verify.py --osdi "$TMPDIR/psp6.osdi"
python3 -B scripts/psp103/circuits.py --osdi "$TMPDIR/psp6.osdi"
cargo nextest run --release --locked -p electra-circuit --test ngspice_conformance psp103
```

Use Python 3.11+ with assertions. Add `--registry-version 0.19.0` to verify.py after publication. The scripts use ngspice in batch mode with startup files disabled and explicit pre_osdi. circuits.py checks 16 committed files byte for byte. A byte difference requires inspection before regeneration. The Rust tests replay the committed data without external tools.

### Native contract

Use local parameters (SWGEO=0), uniform NEFF=5×10²³ m⁻³, TOX=2.2 nm, VFB=−0.95 V, 300.15 K. Electra BETN is gain β=0.002 A/V². For the reference set BETN=β/Cox′ with Cox′=3.9 ε₀/TOX and total circuit COX=W L Cox′. The scripts disable quantum, gate depletion, junction, impact, gate leakage and GIDL terms. Use SI constants in Electra and the model’s historical constants in the reference.

One symmetric body shift moves the gate and both quasi-Fermi levels together. Reject parameter sets permitting nonpositive mobility under forward bulk bias. Compute the ordered long-channel effective drain drop d/(1+(d/s)³)^(1/3) with the 98% pinch-off criterion and AX=3. The signed correction starts with Vds·|Vds|³, preserving three continuous derivatives at zero. The reduced model does not satisfy the full RF smoothness target in §3.6. Reverse the endpoints for negative bias. Native velocity saturation acts separately on transport. Ward–Dutton storage retains the physical separation. Channel noise uses the first and second moments of terminal injection slopes. At equilibrium both slopes equal gds, yielding 4 kT gds. The noise, partition, high-field and CLM laws remain reduced approximations. No foundry deck, short-channel extraction or full noise equivalence is certified.

### Evidence

- Six manufactured equilibrium conductances and six signed secants at 2⁻²⁴ V differ by less than 9.7 ppm. See standards.py for the independent implicit derivative and interval bounds. Twenty-four additional cases check reversal, polarity, XCOR and signed saturation factors. Sixteen finite drain currents require ≤2% relative error. Peak error falls from 8.09% before pinch-off correction to 0.361%.
- Two CMOS inverters and two common-source amplifiers exercise local and rail body connections. Compare DC transfer and TR-BDF2 output voltage and signed supply current, then AC real and imaginary voltage independently. All 1,644 measurements use the existing 2% relative / 1e−12 absolute pointwise criterion. The unchanged baseline failed ten of twelve analyses. The intermediate common-shift solver still missed six values on the original decks. Keep both original and additional decks.

## 5. Live `ngspice-47` Conformance Receipts (`#273`)

Verified against live `/opt/homebrew/bin/ngspice` (`ngspice-47`, compiled with KLU Direct Linear Solver; XSPICE code models in `/opt/homebrew/Cellar/libngspice/47/lib/ngspice/*.cm`; no `.osdi` binaries or `openvaf` bundled in the Homebrew bottle).

### 5.1 Built-in Model Availability in `ngspice-47`

| Model | SPICE `.model` Card | Built-in `ngspice-47` Status | Differential Verification |
| :--- | :--- | :--- | :--- |
| **BSIM3v3.3** | `NMOS`/`PMOS` `LEVEL=8` & `LEVEL=49` (`VERSION=3.3.0`) | **Supported natively** (`BSIM3` v3.3.0) | **Verified** (`bsim3-amp.cir`, `bsim3-inverter.cir`) |
| **VBIC** | `NPN`/`PNP` `LEVEL=4` (3/4-pin & 5-pin thermal `RTH`/`CTH`) | **Supported natively** (`vbic`) | **Verified** (`vbic-amp.cir`, `vbic-thermal.cir`) |
| **HICUM/L2** | `NPN`/`PNP` `LEVEL=8` (3/4-pin & 5-pin thermal `FLSH=1`) | **Supported natively** (`hicum2` v2.4.0) | **Verified** (`hicum-amp.cir`, `hicum-thermal.cir`) |
| **PSP 103** | PSP103_VA | Requires an explicit model library | [External qualification and native replay](#4-psp103-qualification) |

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

