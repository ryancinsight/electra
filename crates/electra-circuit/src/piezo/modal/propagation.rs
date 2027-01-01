//! Linear forcing via the impulse response and its first two integrals.
//! Subtracting a particular ramp solution loses the entire response for
//! separated poles. Evaluate the convolution itself, including its Norton slope.

#[derive(Clone, Copy, Debug, Default)]
pub(in crate::piezo) struct Response {
    qq: f64,
    vv: f64,
    impulse: f64,
    curvature: f64,
    reverse_slope: f64,
    reverse_acceleration: f64,
    step: f64,
    ramp: f64,
}

/// Solve m q'' + b q' + k q = f0 + (f1-f0)t/h. For unit-mass impulse
/// response g, the homogeneous columns are (g'+b/m g, -k/m g) and (g,g').
/// Integrating g once and twice supplies the step and ramp terms. The
/// velocity derivative with respect to f1 is therefore integral(g)/(mh).
#[allow(clippy::too_many_arguments)]
pub(super) fn step_mode_duhamel(
    q0: f64,
    v0: f64,
    mass: f64,
    b: f64,
    k: f64,
    f0: f64,
    f1: f64,
    h: f64,
) -> (f64, f64, f64, f64) {
    response(k / mass, b / mass, h).advance(q0, v0, mass, k, f0, f1, h)
}

impl Response {
    /// Reuse the same impulse moments for the Norton intercept and actual load.
    /// Apply the solved endpoint force before rounding the mechanical response.
    #[allow(clippy::too_many_arguments)]
    #[inline]
    pub(super) fn advance(
        &self,
        q0: f64,
        v0: f64,
        mass: f64,
        k: f64,
        f0: f64,
        f1: f64,
        h: f64,
    ) -> (f64, f64, f64, f64) {
        let r = self;
        let delta = (f1 - f0) / mass;
        let q = r.qq * q0 + r.impulse * v0 + r.step * (f0 / mass) + r.ramp * delta;
        // Expand about the smaller endpoint force. For a falling ramp the
        // weight of delta is integral(g)/h - g(h), tiny for a stiff channel.
        // Differentiate the convolution. A force residual can discard both
        // magnitude and sign when b*v rounds to the entire applied force.
        let (force, slope, acceleration_weight) = if f1.abs() < f0.abs() {
            (f1, r.reverse_slope, r.reverse_acceleration)
        } else {
            (f0, r.step / h, r.impulse / h)
        };
        let drive = (force - k * q0) / mass;
        let v = r.vv * v0 + (r.impulse * drive + slope * delta);
        let acceleration = r.curvature * v0 + (r.vv * drive + acceleration_weight * delta);
        (q, v, acceleration, (r.step / h) / mass)
    }
}

/// In scaled time u=t/h let G=g(hu)/h. Then G(0)=0, G'(0)=1 and
/// G'' + y G' + x² G = 0. Integrate each Taylor coefficient of G directly.
/// For x,y <= 1 the companion matrix has infinity norm <= 2. The tail
/// after degree 26 is at most exp(2) 2^27/27! < 1e-19 in that norm.
fn small(x: f64, y: f64, h: f64) -> Response {
    let (mut previous, mut term) = (0., 1.);
    let (mut impulse, mut vv, mut step, mut ramp) = (0., 0., 0., 0.);
    // On a falling ramp g(h)/h - g'(h) has no constant term. Sum it
    // directly so a short undamped step retains its O(x²) restoring force.
    let mut reverse_acceleration = 0.;
    for n in 1..=27 {
        let n = f64::from(n);
        impulse += term;
        vv += n * term;
        reverse_acceleration += (1. - n) * term;
        let integral = term / (n + 1.);
        step += integral;
        ramp += integral / (n + 2.);
        (previous, term) = (term, -(y * term + x * x * previous / n) / (n + 1.));
    }
    Response {
        qq: vv + y * impulse,
        vv,
        impulse: h * impulse,
        curvature: -(y * vv + x * x * impulse) / h,
        reverse_slope: h * (step - impulse),
        reverse_acceleration,
        step: h * (h * step),
        ramp: h * (h * ramp),
    }
}

/// First and second integrals of exp(-x u) at u=1. For x <= 1 use
/// Σ (-x)^j/(j+2)! to avoid subtracting two nearly equal numbers.
/// The alternating remainder after j=17 is bounded by 1/20!.
fn integrals(x: f64) -> (f64, f64) {
    if x <= 1. {
        let mut second = 1.;
        for j in (3..=19).rev() {
            second = 1. - x * second / f64::from(j);
        }
        second *= 0.5;
        (1. - x * second, second)
    } else {
        let first = -(-x).exp_m1() / x;
        (first, (1. - first) / x)
    }
}

// For x near zero, φ1(-x) - exp(-x) = x [φ1(-x) - φ2(-x)].
// Select this form while the two moments are well separated.
fn reverse_weight(x: f64, first: f64, second: f64, decay: f64) -> f64 {
    if x <= 1. {
        x * (first - second)
    } else {
        first - decay
    }
}

pub(super) fn response(w2: f64, damping: f64, h: f64) -> Response {
    let w = w2.sqrt();
    let sigma = 0.5 * damping;
    let (x, y) = (w * h, damping * h);
    if x.max(y) <= 1. {
        return small(x, y, h);
    }
    let (qq, impulse, vv, step) = if sigma > w {
        // Positive decay rates a,b satisfy ab=w². Use their product for
        // the slow pole and expm1 for the divided difference as b -> a.
        let beta = (sigma - w).sqrt() * (sigma + w).sqrt();
        let b = sigma + beta;
        let a = w2 / b;
        let slow = (-a * h).exp();
        let fast = (-b * h).exp();
        let gap = 2. * beta;
        let g = slow * (-(-gap * h).exp_m1() / gap);
        let qq = slow + a * g;
        let vv = fast - a * g;
        if a <= 0.5 * b {
            // Well separated poles and (a+b)h>1 imply bh>2/3.
            // Integrate each decay before differencing. This avoids
            // division by w² when the slow pole barely moves.
            let (sa, ra) = integrals(a * h);
            let (sb, rb) = integrals(b * h);
            return Response {
                qq,
                vv,
                impulse: g,
                reverse_acceleration: g / h - vv,
                // g' = exp(-bt) - a g, so g'' = a²g - (a+b)exp(-bt).
                curvature: a * (a * g) - damping * fast,
                reverse_slope: (reverse_weight(a * h, sa, ra, slow)
                    - reverse_weight(b * h, sb, rb, fast))
                    / gap,
                step: h * ((sa - sb) / gap),
                ramp: h * ((ra - rb) / gap),
            };
        }
        (qq, g, vv, (1. - qq) / w2)
    } else {
        let wd = if sigma == 0. {
            w
        } else {
            (w - sigma).sqrt() * (w + sigma).sqrt()
        };
        let decay = (-sigma * h).exp();
        let (sn, cs) = (wd * h).sin_cos();
        let g = decay * if wd == 0. { h } else { sn / wd };
        // Resolve 1 - exp(-σh) cos(ωd h) even within one ulp of
        // a complete undamped period. For cos >= 0 use the conjugate.
        let versine = if cs >= 0. {
            sn * sn / (1. + cs)
        } else {
            1. - cs
        };
        let step = (-(-sigma * h).exp_m1() + decay * versine - sigma * g) / w2;
        (decay * cs + sigma * g, g, decay * cs - sigma * g, step)
    };
    // Integrate g'' + damping*g' + w²*g = 0 once and twice.
    let ramp = (1. - (impulse + damping * step) / h) / w2;
    Response {
        qq,
        vv,
        impulse,
        curvature: -damping * vv - w2 * impulse,
        reverse_slope: step / h - impulse,
        reverse_acceleration: impulse / h - vv,
        step,
        ramp,
    }
}
