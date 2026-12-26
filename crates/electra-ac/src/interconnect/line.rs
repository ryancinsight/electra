use super::CoaxSection;
use crate::{
    Capacitance, Complex64, ElectricConductance, ElectricalImpedance, Frequency, Inductance,
    Length, Time,
};
use std::f64::consts::TAU;

/// Uniform line described by its four integrated RLGC parameters over the route.
#[derive(Clone, Copy, Debug)]
pub struct Line {
    r: f64,
    l: f64,
    g: f64,
    c: f64,
}
/// Power-wave scattering coefficients for a symmetric reciprocal network.
/// The diagonal entries are equal and the off-diagonal entries are equal.
#[derive(Clone, Copy, Debug)]
pub struct TwoPort {
    /// Input (also output) reflection coefficient.
    pub reflection: Complex64,
    /// Forward (also reverse) transmission coefficient.
    pub transmission: Complex64,
}
impl TwoPort {
    /// Largest singular value of this symmetric scattering matrix.
    pub fn maximum_gain(self) -> f64 {
        (self.reflection + self.transmission)
            .norm()
            .max((self.reflection - self.transmission).norm())
    }
    /// Input reflection for a load with the supplied power-wave reflection coefficient.
    /// An undefined terminated pole or nonfinite result returns None.
    pub fn terminated(self, load: Complex64) -> Option<Complex64> {
        let input = self.reflection
            + self.transmission * self.transmission * load
                / (Complex64::from(1.) - self.reflection * load);
        (input.re.is_finite() && input.im.is_finite()).then_some(input)
    }
}
impl Line {
    /// Assemble a distributed line from the total series R/L and shunt G/C.
    pub fn new(
        r: ElectricalImpedance,
        l: Inductance,
        g: ElectricConductance,
        c: Capacitance,
    ) -> Option<Self> {
        let (r, l, g, c) = (r.into_base(), l.into_base(), g.into_base(), c.into_base());
        ([r, l, g, c].iter().all(|x| x.is_finite()) && r >= 0. && g >= 0. && l > 0. && c > 0.)
            .then_some(Self { r, l, g, c })
    }
    /// Assemble a lossless route from a solved cross section and its physical length.
    pub fn from_section(section: CoaxSection, length: Length) -> Option<Self> {
        Self::new(
            ElectricalImpedance::default(),
            Inductance::from_base(section.inductance_per_length.into_base() * length.into_base()),
            ElectricConductance::default(),
            Capacitance::from_base(section.capacitance_per_length.into_base() * length.into_base()),
        )
    }
    /// High-frequency one-way propagation time in seconds.
    pub fn flight_time(self) -> Time {
        Time::from_base(self.l.sqrt() * self.c.sqrt())
    }
    /// Transmission of the first front and what each further pass keeps, for frequencies far
    /// above the losses.
    pub(crate) fn fronts(self, reference: f64) -> [f64; 2] {
        let impedance = (self.l / self.c).sqrt();
        let reflection = (impedance - reference) / (impedance + reference);
        let loss = (-0.5 * (self.r / impedance + self.g * impedance)).exp();
        let kept = reflection * reflection;
        [(1. - kept) * loss, kept * loss * loss]
    }
    /// Time after which the charge and the current of the line have settled, beside fronts.
    pub(crate) fn settling(self, reference: f64) -> f64 {
        let Self { r, l, g, c } = self;
        l.sqrt() * c.sqrt() + (r + reference) * c + l * (g + 1. / reference)
    }
    /// Solve the telegrapher equations at positive frequency with equal real port references.
    /// Every hyperbolic term carries the decaying factor `exp(-gamma)`, so long
    /// attenuating routes do not overflow. The series and shunt terms enter as
    /// `sinh(gamma) / gamma`, so an electrically short route, or one whose
    /// characteristic impedance is far from the reference, keeps its reflection.
    pub fn at(self, frequency: Frequency, reference: ElectricalImpedance) -> Option<TwoPort> {
        let w = TAU * frequency.into_base();
        let reference = reference.into_base();
        if !w.is_finite() || w <= 0. || !reference.is_finite() || reference <= 0. {
            return None;
        }
        self.scatter(Complex64::new(0., w), reference)
    }
    /// The coefficients at a complex frequency with parts that are not negative.
    pub(crate) fn scatter(self, s: Complex64, reference: f64) -> Option<TwoPort> {
        let z = Complex64::new(self.r + s.re * self.l, s.im * self.l);
        let y = Complex64::new(self.g + s.re * self.c, s.im * self.c);
        // The product lies in the upper half plane, so the principal root is the
        // forward branch: attenuation and phase are both nonnegative.
        let gamma = (z * y).sqrt();
        // 1 - exp(-2 gamma), which is 2 sinh(gamma) exp(-gamma).
        let rise = -(gamma * -2.).exp_m1();
        // sinh(gamma) exp(-gamma) / gamma, one in the limit of a vanishing route.
        let sinhc = if gamma == Complex64::default() {
            Complex64::from(1.)
        } else {
            rise * 0.5 / gamma
        };
        let series = z / reference * sinhc;
        let shunt = y * reference * sinhc;
        // 2 cosh(gamma) exp(-gamma) plus both sinh terms.
        let denominator = Complex64::from(2.) - rise + series + shunt;
        let s = TwoPort {
            reflection: (series - shunt) / denominator,
            transmission: (-gamma).exp() * 2. / denominator,
        };
        [s.reflection, s.transmission]
            .iter()
            .all(|x| x.re.is_finite() && x.im.is_finite())
            .then_some(s)
    }
}
