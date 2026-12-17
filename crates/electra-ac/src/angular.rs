//! One conversion from cyclic frequency to angular frequency.
//!
//! Subnormal and overflow products keep the factor ordering that the nodal
//! and coupled-winding kernels already proved. The factor itself is
//! [`AngularFrequency::from_frequency`] at one hertz, which is τ.

use aequitas::systems::si::quantities::AngularFrequency;

use crate::{Capacitance, ElectricalImpedance, Frequency, Inductance};

/// Phase rate `ω = 2πf` (SI Brochure §2.3.4).
#[inline]
pub(crate) fn angular(frequency: Frequency) -> AngularFrequency {
    AngularFrequency::from_frequency(frequency)
}

/// The dimensionless `2π` produced by [`angular`] at one hertz.
///
/// For every finite binary64 value this equals `f64::consts::TAU`. Callers
/// that multiply an already-formed product by τ use this so the association
/// `(f · x) · τ` or `τ · (f · x)` stays where the kernel put it.
#[inline]
pub(crate) fn cycle() -> f64 {
    angular(Frequency::from_base(1.0)).into_base()
}

/// Imaginary admittance `ωC` of a capacitor.
///
/// When `f · C` is subnormal, τ scales the larger factor first.
#[inline]
pub(crate) fn capacitor_susceptance(frequency: Frequency, capacitance: Capacitance) -> f64 {
    let hz = frequency.into_base();
    let capacitance = capacitance.into_base();
    let product = hz * capacitance;
    let tau = cycle();
    if product < f64::MIN_POSITIVE {
        (tau * hz.max(capacitance)) * hz.min(capacitance)
    } else {
        tau * product
    }
}

/// Imaginary admittance `-1/(ωL)` of an inductor.
///
/// When `f · L` overflows, the reciprocal is formed from the larger factor first.
#[inline]
pub(crate) fn inductor_susceptance(frequency: Frequency, inductance: Inductance) -> f64 {
    let hz = frequency.into_base();
    let inductance = inductance.into_base();
    let product = hz * inductance;
    let tau = cycle();
    if product.is_infinite() {
        -(tau.recip() / hz.max(inductance)) / hz.min(inductance)
    } else {
        -tau.recip() / product
    }
}

/// Series reactance `ωL`.
///
/// A subnormal `f · L` multiplies τ into the larger of `f` and `L` first.
#[inline]
pub(crate) fn inductive_reactance(
    frequency: Frequency,
    inductance: Inductance,
) -> ElectricalImpedance {
    let product: ElectricalImpedance = frequency * inductance;
    let tau = cycle();
    if product.into_base() < f64::MIN_POSITIVE {
        if frequency.into_base() >= inductance.into_base() {
            (frequency * tau) * inductance
        } else {
            frequency * (inductance * tau)
        }
    } else {
        product * tau
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use core::f64::consts::TAU;

    #[test]
    fn one_hertz_is_tau_and_ordinary_products_match_the_previous_association() {
        assert_eq!(cycle(), TAU);
        let frequency = Frequency::from_base(3.5);
        assert_eq!(angular(frequency).into_base(), TAU * 3.5);
        let capacitance = Capacitance::from_base(2.0e-6);
        let inductance = Inductance::from_base(4.0e-3);
        assert_eq!(
            capacitor_susceptance(frequency, capacitance),
            TAU * (3.5 * 2.0e-6)
        );
        assert_eq!(
            inductive_reactance(frequency, inductance).into_base(),
            (3.5 * 4.0e-3) * TAU
        );
    }

    #[test]
    fn subnormal_capacitor_product_scales_the_larger_factor_first() {
        let hz: f64 = f64::from_bits(1);
        let capacitance = 0.25_f64;
        let product = hz * capacitance;
        assert!(product < f64::MIN_POSITIVE);
        let expected = (TAU * hz.max(capacitance)) * hz.min(capacitance);
        let susceptance = capacitor_susceptance(
            Frequency::from_base(hz),
            Capacitance::from_base(capacitance),
        );
        assert_eq!(susceptance, expected);
        assert_eq!(susceptance.to_bits(), 2);
    }
}
