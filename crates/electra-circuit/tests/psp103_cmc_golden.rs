//! CMC PSP 103.6 golden-equation verification suite (`#433` Track A, zero external `.osdi` deps).
//!
//! Checks native endpoint approximations and shared PSP 103.6 factors using CODATA 2022
//! constants from `aequitas`:
//! 1. Surface-potential equation residual `|x + G * S(x, x_n) - x_g| / (1 + |x_g|) < 1e-12`
//!    across accumulation, flatband, depletion, weak/moderate/strong inversion, and consistent
//!    `n_i(300.15 K) == 8.7780912583e15 m⁻³` (classical intrinsic density).
//! 2. Midpoint depletion charge `q_bm = G sqrt(exp(-x_eff) + x_eff - 1)` and linearization factor
//!    `alpha_nochain` approaching `1 + G / sqrt(2) = 2.146065114490137` at flatband.
//! 3. 8-decade subthreshold slope parity `< 1e-4` against the exact surface-potential weak-inversion
//!    slope.
//! 4. `TOX`-scaled `MUE` (`2.2 nm` vs `4.4 nm`) + `THEMU` / `ETAMU` / `CS` / `XCOR` CMC mobility
//!    equation parity and Jacobian accuracy.
//! 5. Mobility-coupled `G_vsat` (`THESAT`, `THESATB`, `THESATG`), pinch-off-excess `G_clm` with
//!    `g_ds(V_ds = 0)` bit-for-bit independent of `ALP`, `CompactAdapter::limit` exact preservation
//!    when `V_s != 0`, and direct `CompactModelPlugin` parity on `Psp103`.
//! 6. Ward–Dutton 40/60 charge conservation (`sum Q == 0`, `Q_d / Q_i -> 0.4`, `Q_s / Q_i -> 0.6`,
//!    `C_gs -> (2/3) C_ox`, central FD `dQ/dV < 1e-7`) + outer fringe `CFR`.
//! 7. Variant B exact Nyquist-preserving thermal noise (`< 1e-12` at `V_ds = 0` across all bias
//!    regions) + McWhorter `1/f^EF` `.NOISE` slope parity via both `psp103_mosfet` and
//!    `CompactModelPlugin`.
//! 8. `250..400 K` temperature sweep verifying `n_i(T)`, `phi_B(T)`, and all CMC temperature
//!    exponents (`STBET`, `STMUE`, `STTHEMU`, `STCS`, `STXCOR`, `STTHESAT`, `STRD`/`STRS`/`STRG`).

use std::sync::Arc;

use aequitas::systems::si::constants::{
    BOLTZMANN_CONSTANT, ELEMENTARY_CHARGE, VACUUM_PERMITTIVITY,
};
use aequitas::systems::si::quantities::{
    Capacitance, ElectricPotential, ElectricalImpedance, Frequency, Length,
    ThermodynamicTemperature,
};
use electra_circuit::nonlinear::{NewtonOptions, NoiseSpec, NonlinearCircuit};
use electra_circuit::semiconductor::{
    CompactAdapter, CompactModel, CompactModelPlugin, PerVolt, Polarity, Psp103, Psp103CmcParams,
    Psp103Spec,
};
use electra_circuit::{Dimensionless, parse, parse_nonlinear};

const K_B: f64 = *BOLTZMANN_CONSTANT.as_base();
const Q_E: f64 = *ELEMENTARY_CHARGE.as_base();
const EPS_0: f64 = *VACUUM_PERMITTIVITY.as_base();
const EPS_SI: f64 = 11.8 * EPS_0;
const EPS_OX: f64 = 3.9 * EPS_0;

fn v(val: f64) -> ElectricPotential {
    ElectricPotential::from_base(val)
}

/// Independent reference evaluation of the signed semiconductor field function `S(x, x_n)`.
fn ref_field_s(x: f64, xn: f64) -> f64 {
    if x.abs() < 1e-4 {
        let e_neg_xn = (-xn).exp();
        let a = 1.0 + e_neg_xn;
        let b = 1.0 - e_neg_xn;
        let g = a / 2.0 - b * x / 6.0 + a * x * x / 24.0 - b * x * x * x / 120.0;
        return x * g.sqrt();
    }
    let f_dep = (-x).exp_m1() + x;
    let f_inv = (x - xn).exp() - (x + 1.0) * (-xn).exp();
    let sgn = if x >= 0.0 { 1.0 } else { -1.0 };
    sgn * (f_dep + f_inv).max(0.0).sqrt()
}

/// Independent reference normalized inversion charge `q_i(x, x_n)` matching smooth `x_eff(0.05)`.
fn ref_qi(x: f64, xn: f64, g: f64) -> f64 {
    let x_eff = 0.5 * (x + x.hypot(0.05));
    let f_dep = (-x_eff).exp_m1() + x_eff;
    let one_minus_lin = -(-x_eff).exp_m1() - x_eff * (-x_eff).exp();
    let f_inv = (x - xn).exp() * one_minus_lin;
    let s_dep = f_dep.sqrt();
    let s_tot = (f_dep + f_inv).sqrt();
    g * f_inv / (s_tot + s_dep)
}

/// Long-channel 103.6 saturation in thermal units. Evaluate the
/// quadratics in the manual independently of the dual-number solver.
fn drain_drop(x: f64, n: f64, g: f64, applied: f64) -> f64 {
    let t = (x + x.hypot(0.05)) / 2.;
    let depletion = ((-t).exp_m1() + t).sqrt();
    let alpha = 1. + 0.5 * g * (-(-t).exp_m1()) / depletion;
    let qi = ref_qi(x, n, g);
    let h = g * depletion + qi;
    let k = qi * (2. * g * depletion + qi);
    let a = h + 0.5 * g * g;
    let limit = if k == 0. {
        50_f64.ln()
    } else {
        let p = 1. + qi / alpha;
        let q = 0.98 * k / (a + (a * a - 0.98 * k).sqrt());
        let phi = 2. * p * q / (p + q + ((p + q).powi(2) - 3.96 * p * q).sqrt());
        phi - (1. + phi * (phi - 2. * a) / k).ln()
    };
    applied / (1. + (applied / limit).powi(3)).cbrt()
}

/// Reference follows the ordered-source construction in Eqs. 4.92–104.
fn correction(vsb: f64, vds: f64, phi: f64) -> f64 {
    let delta = 0.05 * phi;
    let lower = |a: f64, b: f64| (a + b - ((a - b).powi(2) + delta.powi(2)).sqrt()) / 2.;
    -lower(lower(vsb, vsb + vds) + 0.95 * phi, 0.) + lower(0.95 * phi - delta / 2., 0.)
}

fn body_bias(vsb: f64, vds: f64, phi: f64) -> f64 {
    vsb + correction(vsb, vds, phi) + (vds - ((vds * vds + 0.01).sqrt() - 0.1)) / 2.
}

#[path = "psp103_cmc_golden/charge_noise.rs"]
mod charge_noise;
#[path = "psp103_cmc_golden/electrostatics.rs"]
mod electrostatics;
#[path = "psp103_cmc_golden/temperature.rs"]
mod temperature;
#[path = "psp103_cmc_golden/transport.rs"]
mod transport;
