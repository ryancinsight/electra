//! Common transport primitive for channel current and Ward–Dutton partition.
//!
//! Write q = l + d y, where l is the smaller endpoint, d = h-l and y ∈ [0,1].
//! The DC law is dF/dq = w(q) = 2+2q-q₀/(q+q₀). Thus the fractional length
//! measured from l is B(y) = A(y)/A(1) with
//! A(y) = ∫₀ʸ w(l+d z) dz = a y + d y² - k L(y),
//! a = 2+2l, k = q₀/(l+q₀), t = d/(l+q₀), L(y) = log1p(t y)/t.
//! Unlike subtracting two primitives, A(1) ≥ 1 even at equal endpoints.
//! Integration by parts gives ∫q dB = h - d∫B and ∫q B dB = (h - d∫B²)/2.
//! The remaining partition is ∫q(1-B) dB. This keeps charge and current
//! consistent with the *same* longitudinal coordinate and gives continuous
//! values and derivatives at zero drain bias.

use super::Dual5;

pub(super) struct Channel {
    low: Dual5,
    high: Dual5,
    reverse: bool,
    t: f64,
    k: f64,
    end: f64,
    mean: f64,
    wl: f64,
    wh: f64,
}
impl Channel {
    pub fn new(source: Dual5, drain: Dual5, q0: f64) -> Self {
        let reverse = source.v < drain.v;
        let (low, high) = if reverse {
            (source, drain)
        } else {
            (drain, source)
        };
        let d = high.v - low.v;
        let t = d / (low.v + q0);
        let k = q0 / (low.v + q0);
        let end = if t == 0. { 1. } else { t.ln_1p() / t };
        let mean = 2. + low.v + high.v - k * end;
        let weight = |q: f64| 1. + 2. * q + q / (q + q0);
        Self {
            low,
            high,
            reverse,
            t,
            k,
            end,
            mean,
            wl: weight(low.v),
            wh: weight(high.v),
        }
    }
    /// Endpoint differentiation of F(h)-F(l) avoids differentiating log ratios.
    pub fn current(&self) -> Dual5 {
        let forward = Dual5 {
            v: (self.high.v - self.low.v) * self.mean,
            d: std::array::from_fn(|i| self.wh * self.high.d[i] - self.wl * self.low.d[i]),
        };
        if self.reverse { -forward } else { forward }
    }
    /// Returns normalized drain and source charges. For the high partition,
    /// dQh/dh = w(h)∫B²/A(1) and dQh/dl = w(l)∫B(1-B)/A(1) by Leibniz'
    /// rule. Interchange B and 1-B for the low partition. At d=0, B=y and
    /// the weights become 1/3 and 1/6, independent of the chosen orientation.
    pub fn partition(&self) -> (Dual5, Dual5) {
        let d = self.high.v - self.low.v;
        let [l0, l1, l2, square] = moments(self.t, self.end);
        // Normalize coefficients before squaring. All are bounded by two.
        let a = 2. * (1. + self.low.v) / self.mean;
        let b = d / self.mean;
        let k = self.k / self.mean;
        let first = a * 0.5 + b / 3. - k * l0;
        let second =
            a * a / 3. + a * b * 0.5 + b * b / 5. - 2. * k * (a * l1 + b * l2) + k * k * square;
        let mixed = first - second;
        let complement = 1. - first - mixed;
        let make = |v: f64, lo: f64, hi: f64| Dual5 {
            v,
            d: std::array::from_fn(|i| {
                lo * (self.wl / self.mean) * self.low.d[i]
                    + hi * (self.wh / self.mean) * self.high.d[i]
            }),
        };
        let low = make(0.5 * (self.low.v + d * complement), complement, mixed);
        let high = make(0.5 * (self.low.v + d * (1. - second)), mixed, second);
        if self.reverse {
            (high, low)
        } else {
            (low, high)
        }
    }
}

/// ∫ y^j L(y) dy for j=0,1,2 and ∫ L², all on [0,1].
fn moments(t: f64, end: f64) -> [f64; 4] {
    if t < 0.5 {
        // Integrate the log series term by term. The Cauchy product for
        // L² has coefficient 2 H_(n+1)/(n+2) before integration. All four
        // coefficient magnitudes are ≤1. The discarded tail is bounded by
        // 2 t^N, at most 2^-59 (less than a binary64 ulp of any moment).
        let mut sum = [0.; 4];
        let mut harmonic = 0.;
        let mut power = 1.;
        for n in 1..=60 {
            let n = f64::from(n);
            harmonic += 1. / n;
            for (j, s) in sum[..3].iter_mut().enumerate() {
                *s += power / (n * (n + 1. + j as f64));
            }
            sum[3] += power * 2. * harmonic / ((n + 1.) * (n + 2.));
            power *= -t;
            if power.abs() <= f64::EPSILON / 128. {
                break;
            }
        }
        return sum;
    }
    // H_j = ∫ y^j/(1+t y) dy. H_0=L(1) and H_j=(1/j-H_(j-1))/t.
    // One integration by parts gives (L(1)-H_(j+1))/(j+1).
    let h1 = (1. - end) / t;
    let h2 = (0.5 - h1) / t;
    let h3 = (1. / 3. - h2) / t;
    let l0 = end - h1;
    [
        l0,
        (end - h2) * 0.5,
        (end - h3) / 3.,
        (1. + 1. / t) * end * end - 2. * l0 / t,
    ]
}
