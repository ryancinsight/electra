//! Step response of a uniform line between equal loads.
use super::Line;
use crate::Complex64;
use std::f64::consts::{LN_10, PI};

/// Nodes of the inversion of a Laplace transform.
const NODES: usize = 14;

/// Voltage at the far load for a source step of two volts behind the near load, so that a
/// line without losses between matched loads gives one volt.
///
/// The response is a sum over the passes of the wave. The transform of each pass, without its
/// delay, is smooth, and its inversion on a contour around the negative axis (Trefethen,
/// Weideman and Schmelzer 2006) is exact to about twelve digits at any time. Once the fronts
/// have faded, the transform of the whole response takes the place of the passes.
pub(crate) struct StepResponse {
    line: [f64; 4],
    reference: f64,
    flight: f64,
    /// The first front, and what a further round trip leaves of it.
    first: f64,
    kept: f64,
    /// All frequencies pass alike.
    plain: bool,
    /// Passes after which the fronts have faded.
    passes: f64,
    /// Points of the contour and their weights for a step.
    nodes: [(Complex64, Complex64); NODES],
}

/// Quotient of numbers far from the limits of their range.
fn over(a: Complex64, b: Complex64) -> Complex64 {
    a * b.conj() * b.norm_sqr().recip()
}

impl StepResponse {
    pub(super) fn new([r, l, g, c]: [f64; 4], reference: f64) -> Self {
        let impedance = l.sqrt() / c.sqrt();
        let flight = l.sqrt() * c.sqrt();
        let reflection = (impedance - reference) / (impedance + reference);
        let [series, shunt] = [r / impedance, g * impedance];
        let loss = (-0.5 * (series + shunt)).exp();
        let n = 2. * NODES as f64;
        let nodes = std::array::from_fn(|k| {
            let angle = (2 * k + 1) as f64 * PI / n;
            let (sin, cos) = (0.6407 * angle).sin_cos();
            let point = n * Complex64::new(0.5017 * angle * cos / sin - 0.6122, 0.2645 * angle);
            let bend = 0.5017 * cos / sin - 0.5017 * 0.6407 * angle / (sin * sin);
            // Two conjugate halves, over the imaginary unit.
            let weight = point.exp() * Complex64::new(2. * 0.2645, -2. * bend);
            (point, over(weight, point))
        });
        let mut own = Self {
            line: [r, l, g, c],
            reference,
            flight,
            first: (1. - reflection * reflection) * loss,
            kept: (reflection * loss).powi(2),
            plain: (series - shunt).abs() < 1e-13,
            passes: 0.,
            nodes,
        };
        // The slowest resonance decays no faster than the wave at half a turn per pass.
        let (_, squared, fade) = own.wave(Complex64::new(0., PI / flight));
        let resonance = squared.norm() * (-2. * fade.re).exp();
        let decay = -own.kept.max(resonance).ln();
        own.passes = (20. * LN_10 / decay).max(8.);
        own
    }

    /// Time by which all but the fronts has settled to 1e-7.
    pub(crate) fn settling(&self) -> f64 {
        let ([r, l, g, c], reference) = (self.line, self.reference);
        self.flight + 8. * ((r + reference) * c + l * (g + reference.recip()))
    }

    /// Propagation, squared reflection at a load and propagation beside the delay.
    fn wave(&self, s: Complex64) -> (Complex64, Complex64, Complex64) {
        let [r, l, g, c] = self.line;
        // Both roots lie in the same half plane as `s`, so the only cut of the product is
        // between the two rates of loss on the negative axis.
        let [series, shunt] = [(s * l + r).sqrt(), (s * c + g).sqrt()];
        let propagation = series * shunt;
        let delay = s * self.flight;
        let beside = over(s * (r * c + l * g) + r * g, propagation + delay);
        let load = shunt * self.reference;
        let reflection = over(series - load, series + load);
        (propagation, reflection * reflection, beside)
    }

    /// Invert the transform of a response to a step at a positive time.
    fn invert(&self, time: f64, response: impl Fn(Complex64) -> Complex64) -> f64 {
        let part = |&(point, weight): &(Complex64, Complex64)| {
            let value = weight * response(point * time.recip());
            value.re
        };
        self.nodes.iter().map(part).sum()
    }

    /// Passes that have arrived by `time`.
    fn arrived(&self, time: f64) -> f64 {
        (0.5 * (time / self.flight + 1.)).floor().max(0.)
    }

    /// Inversions that [`at`](Self::at) needs.
    pub(crate) fn work(&self, time: f64) -> f64 {
        if self.plain {
            1.
        } else {
            self.arrived(time).min(self.passes)
        }
    }

    /// Response at `time`. A front that arrives at this time counts half.
    pub(crate) fn at(&self, time: f64) -> f64 {
        let place = time / self.flight;
        // Number of the front at this time.
        let front = (0.5 * (place - 1.)).round();
        let edge = front >= 0. && (2. * front + 1. - place).abs() <= 1e-9 * place;
        let whole = if edge { front } else { self.arrived(time) };
        let half = if edge {
            0.5 * self.first * self.kept.powf(front)
        } else {
            0.
        };
        if whole <= 0. {
            return half;
        }
        if self.plain {
            let sum = if self.kept == 0. {
                1.
            } else {
                let fade = self.kept.ln();
                (whole * fade).exp_m1() / fade.exp_m1()
            };
            return self.first * sum + half;
        }
        if whole > self.passes {
            return self.invert(time, |s| {
                let (propagation, squared, _) = self.wave(s);
                let through = Complex64::from(1.) - squared;
                if propagation.re >= 0. {
                    let pass = (-propagation).exp();
                    over(through * pass, Complex64::from(1.) - squared * pass * pass)
                } else {
                    let pass = propagation.exp();
                    over(through * pass, pass * pass - squared)
                }
            });
        }
        let pass = |number: usize| {
            let since = time - (2 * number + 1) as f64 * self.flight;
            self.invert(since, |s| {
                let (_, squared, beside) = self.wave(s);
                let returns = if number == 0 {
                    Complex64::from(1.)
                } else if squared == Complex64::default() {
                    squared
                } else {
                    (squared.ln() * number as f64).exp()
                };
                let fade = (-beside * (2 * number + 1) as f64).exp();
                (Complex64::from(1.) - squared) * returns * fade
            })
        };
        (0..whole as usize).map(pass).sum::<f64>() + half
    }
}

impl Line {
    /// Step response between two loads of `reference` ohms.
    pub(crate) fn step_response(self, reference: f64) -> StepResponse {
        StepResponse::new(self.parts(), reference)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn passes_and_the_whole_agree_where_they_meet() {
        for (line, reference) in [
            ([2.5, 25e-9, 5e-4, 10e-12], 50.),
            ([400., 25e-9, 1e-3, 10e-12], 20.),
            ([10., 25e-9, 0., 10e-12], 500.),
            ([60., 25e-9, 0., 10e-12], 50.),
        ] {
            let mut response = StepResponse::new(line, reference);
            let time = (2. * response.passes + 5.3) * response.flight;
            let whole = response.at(time);
            response.passes = f64::INFINITY;
            let passes = response.at(time);
            assert!((whole - passes).abs() < 1e-11, "{line:?} {whole} {passes}");
        }
    }
}
