//! Logarithmic coupling between rectangular current filaments.

/// A filament of uniform current density: centre and half extents, in metres.
#[derive(Clone, Copy)]
pub(super) struct Cell {
    pub(super) centre: [f64; 2],
    pub(super) half: [f64; 2],
}

impl Cell {
    pub(super) fn area(&self) -> f64 {
        4. * self.half[0] * self.half[1]
    }

    pub(super) fn mirrored(self) -> Self {
        let [x, y] = self.centre;
        Self {
            centre: [-x, y],
            ..self
        }
    }

    /// Mean of `ln(r)` from `point` over this cell, by its exact antiderivative.
    fn mean_log(&self, point: [f64; 2]) -> f64 {
        let [x, y] = [0, 1].map(|k| {
            let offset = self.centre[k] - point[k];
            [offset - self.half[k], offset + self.half[k]]
        });
        // The mixed second derivative of this function is ln(x² + y²).
        let corner = |x: f64, y: f64| {
            let square = x * x + y * y;
            if x == 0. || y == 0. {
                return 0.;
            }
            x * y * (square.ln() - 3.) + x * x * (y / x).atan() + y * y * (x / y).atan()
        };
        let sum = corner(x[1], y[1]) - corner(x[0], y[1]) - corner(x[1], y[0]) + corner(x[0], y[0]);
        0.5 * sum / self.area()
    }
}

/// Mean of `ln(r)` over two cells, in metres. Symmetric in its arguments.
pub(super) fn coupling(a: &Cell, b: &Cell) -> f64 {
    let [dx, dy] = [0, 1].map(|k| a.centre[k] - b.centre[k]);
    let square = dx * dx + dy * dy;
    let size = |c: &Cell| c.half[0].max(c.half[1]);
    let (small, large) = if size(a) <= size(b) { (a, b) } else { (b, a) };
    // The logarithm is harmonic, so the first correction to the distance between the centres
    // is the difference of the second moments. The next one falls as the fourth power.
    if square > (6. * size(large)).powi(2) {
        let spread = [0, 1].map(|k| (a.half[k].powi(2) + b.half[k].powi(2)) / 3.);
        return 0.5
            * (square.ln() + (spread[0] - spread[1]) * (dy * dy - dx * dx) / square.powi(2));
    }
    // Three-point Gauss rule over the smaller cell.
    let nodes = [
        (-0.6_f64.sqrt(), 5. / 18.),
        (0., 8. / 18.),
        (0.6_f64.sqrt(), 5. / 18.),
    ];
    let mut mean = 0.;
    for (u, wu) in nodes {
        for (v, wv) in nodes {
            let point = [
                small.centre[0] + u * small.half[0],
                small.centre[1] + v * small.half[1],
            ];
            mean += wu * wv * large.mean_log(point);
        }
    }
    mean
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_square_filament_has_its_geometric_mean_distance() {
        // ln(GMD/a) of a square is ln 2 / 3 + π/3 − 25/12, or −0.8050866.
        let square = Cell {
            centre: [0.3, -0.2],
            half: [0.5, 0.5],
        };
        let exact = std::f64::consts::LN_2 / 3. + std::f64::consts::FRAC_PI_3 - 25. / 12.;
        assert!((coupling(&square, &square) - exact).abs() < 2e-3);
    }

    #[test]
    fn near_and_far_rules_agree_where_they_meet() {
        let cell = |x, y, a, b| Cell {
            centre: [x, y],
            half: [a, b],
        };
        let wide = cell(0., 0., 1., 0.05);
        for angle in [0., 0.4, 0.9, 1.57] {
            let at = |r: f64| cell(r * f64::cos(angle), r * f64::sin(angle), 0.3, 0.7);
            let (near, far) = (coupling(&wide, &at(5.999_9)), coupling(&wide, &at(6.000_1)));
            assert!((near - far).abs() < 5e-5, "{angle} {near} {far}");
        }
    }
}
