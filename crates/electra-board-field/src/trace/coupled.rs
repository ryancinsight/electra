//! Coupled two-trace even/odd mode capacitance, inductance, and crosstalk.
use super::{
    Bar, SeriesLoop, ShuntSection, TraceError,
    mesh::divide,
    positive,
    shunt::{Images, Microstrip, Panel, Stripline, solve},
};
use electra_ac::{
    Capacitance, Complex64, Dimensionless, ElectricConductance, ElectricalImpedance, Frequency,
    Inductance, Length, Time, interconnect::Line, touchstone::TouchstoneNP,
};
use std::f64::consts::TAU;

/// Quasi-static even- and odd-mode solution of a symmetric pair of identical rectangular tracks.
///
/// Reuses the exact thick-conductor BEM panel formulation and image series from
/// [`ShuntSection`], imposing even (`+1`) and odd (`-1`) symmetry across the centreline between
/// the two tracks.
#[derive(Clone, Copy, Debug)]
pub struct CoupledShunt {
    /// Even-mode shunt section (both tracks driven to `+V`).
    pub even: ShuntSection,
    /// Odd-mode shunt section (tracks driven to `+V` and `-V`).
    pub odd: ShuntSection,
}

impl CoupledShunt {
    /// Coupled edge-to-edge pair on a dielectric substrate over a wide ground plane, with air above.
    pub fn microstrip(
        track: Bar,
        spacing: Length,
        plane: Bar,
        relative_permittivity: Dimensionless,
    ) -> Result<Self, TraceError> {
        let (rect, plane) = (track.rect(), plane.rect());
        let gap = spacing.into_base();
        let relative = relative_permittivity.into_base();
        if !positive(gap) {
            return Err(TraceError::Geometry);
        }
        let [height] = ShuntSection::gaps([(plane, rect)], relative)?;
        let step = 1e-4;
        let raised = [1., 2.].map(|steps| relative * (1. + steps * step));
        let images = Microstrip::new(height, [1., relative, raised[0], raised[1]]);
        let [even_q, odd_q] = coupled_charges(rect.width, rect.thickness, height, gap, &images)
            .ok_or(TraceError::DynamicRange)?;
        let assemble = |q: [f64; 4]| {
            let rise = 4. * (q[2] - q[1]) - (q[3] - q[1]);
            ShuntSection::assemble(q[0], q[1], rise / (2. * step * q[1]))
        };
        Ok(Self {
            even: assemble(even_q)?,
            odd: assemble(odd_q)?,
        })
    }

    /// Coupled edge-to-edge pair inside a homogeneous dielectric between two wide planes.
    pub fn stripline(
        track: Bar,
        spacing: Length,
        lower: Bar,
        upper: Bar,
        relative_permittivity: Dimensionless,
    ) -> Result<Self, TraceError> {
        let [rect, lower, upper] = [track.rect(), lower.rect(), upper.rect()];
        let gap = spacing.into_base();
        let relative = relative_permittivity.into_base();
        if !positive(gap) {
            return Err(TraceError::Geometry);
        }
        let [below, above] = ShuntSection::gaps([(lower, rect), (rect, upper)], relative)?;
        let plane_spacing = below + rect.thickness + above;
        let [[even_v], [odd_v]] = coupled_charges(
            rect.width,
            rect.thickness,
            below,
            gap,
            &Stripline {
                spacing: plane_spacing,
            },
        )
        .ok_or(TraceError::DynamicRange)?;
        Ok(Self {
            even: ShuntSection::assemble(even_v, even_v * relative, 1.)?,
            odd: ShuntSection::assemble(odd_v, odd_v * relative, 1.)?,
        })
    }

    /// Differential-mode impedance `2 Z_odd`.
    #[must_use]
    pub fn differential_impedance(&self) -> ElectricalImpedance {
        ElectricalImpedance::from_base(2. * self.odd.characteristic_impedance().into_base())
    }

    /// Common-mode impedance `Z_even / 2`.
    #[must_use]
    pub fn common_impedance(&self) -> ElectricalImpedance {
        ElectricalImpedance::from_base(0.5 * self.even.characteristic_impedance().into_base())
    }

    /// Capacitive coupling coefficient `k_C = C_m / C_s = (C_odd - C_even) / (C_odd + C_even)`.
    #[must_use]
    pub fn capacitive_coupling(&self) -> Dimensionless {
        let ce = self.even.capacitance_per_length.into_base();
        let co = self.odd.capacitance_per_length.into_base();
        Dimensionless::from_base((co - ce) / (co + ce))
    }

    /// Inductive coupling coefficient `k_L = L_m / L_s = (L_even - L_odd) / (L_even + L_odd)`.
    #[must_use]
    pub fn inductive_coupling(&self) -> Dimensionless {
        let le = self.even.external_inductance_per_length.into_base();
        let lo = self.odd.external_inductance_per_length.into_base();
        Dimensionless::from_base((le - lo) / (le + lo))
    }

    /// Saturated near-end crosstalk coefficient `NEXT = (k_L + k_C) / 4`.
    #[must_use]
    pub fn near_end_crosstalk(&self) -> Dimensionless {
        let kl = self.inductive_coupling().into_base();
        let kc = self.capacitive_coupling().into_base();
        Dimensionless::from_base(0.25 * (kl + kc))
    }

    /// Weak-coupling far-end crosstalk coefficient `0.5 * (t_odd - t_even) / rise_time`.
    ///
    /// Equal to `0` for homogeneous stripline and negative for microstrip where `v_odd > v_even`.
    /// Returns [`TraceError::Geometry`] if `rise_time` is not finite and positive.
    pub fn far_end_crosstalk(
        &self,
        length: Length,
        rise_time: Time,
    ) -> Result<Dimensionless, TraceError> {
        let l = length.into_base();
        let tr = rise_time.into_base();
        if !l.is_finite() || l < 0. || !positive(tr) {
            return Err(TraceError::Geometry);
        }
        let te = self.even.delay(length).into_base();
        let to = self.odd.delay(length).into_base();
        Ok(Dimensionless::from_base(0.5 * (to - te) / tr))
    }

    /// Export a lossless 4-port Touchstone scattering table (`ports 1,2` on track A,
    /// `ports 3,4` on track B) via exact even/odd modal superposition.
    pub fn to_touchstone_4p(
        &self,
        length: Length,
        frequencies: &[Frequency],
        reference: ElectricalImpedance,
    ) -> Result<TouchstoneNP, TraceError> {
        let l = length.into_base();
        if !l.is_finite() || l < 0. || frequencies.is_empty() {
            return Err(TraceError::Geometry);
        }
        let make_line = |s: &ShuntSection| {
            Line::new(
                ElectricalImpedance::default(),
                Inductance::from_base(s.external_inductance_per_length.into_base() * l),
                ElectricConductance::default(),
                Capacitance::from_base(s.capacitance_per_length.into_base() * l),
            )
        };
        let line_e = make_line(&self.even).ok_or(TraceError::DynamicRange)?;
        let line_o = make_line(&self.odd).ok_or(TraceError::DynamicRange)?;
        let mut points = Vec::with_capacity(frequencies.len());
        for &f in frequencies {
            let se = line_e.at(f, reference).ok_or(TraceError::DynamicRange)?;
            let so = line_o.at(f, reference).ok_or(TraceError::DynamicRange)?;
            points.push((f, assemble_4p_modal(se, so)));
        }
        Ok(TouchstoneNP {
            ports: 4,
            references: vec![reference; 4],
            points,
        })
    }

    /// Export a lossy 4-port Touchstone scattering table incorporating copper skin/proximity
    /// loss from `series` and dielectric loss tangent `loss_tangent`.
    pub fn to_lossy_touchstone_4p(
        &self,
        series: &SeriesLoop,
        loss_tangent: Dimensionless,
        length: Length,
        frequencies: &[Frequency],
        reference: ElectricalImpedance,
    ) -> Result<TouchstoneNP, TraceError> {
        if frequencies.is_empty() {
            return Err(TraceError::Geometry);
        }
        let mut points = Vec::with_capacity(frequencies.len());
        for &f in frequencies {
            let line_e = self
                .even
                .line(series, loss_tangent, length, f)
                .ok_or(TraceError::Resolution)?;
            let line_o = self
                .odd
                .line(series, loss_tangent, length, f)
                .ok_or(TraceError::Resolution)?;
            let se = line_e.at(f, reference).ok_or(TraceError::DynamicRange)?;
            let so = line_o.at(f, reference).ok_or(TraceError::DynamicRange)?;
            points.push((f, assemble_4p_modal(se, so)));
        }
        Ok(TouchstoneNP {
            ports: 4,
            references: vec![reference; 4],
            points,
        })
    }
}

fn assemble_4p_modal(
    se: electra_ac::interconnect::TwoPort,
    so: electra_ac::interconnect::TwoPort,
) -> Vec<Complex64> {
    let s11 = (se.reflection + so.reflection) * 0.5;
    let s21 = (se.transmission + so.transmission) * 0.5;
    let s31 = (se.reflection - so.reflection) * 0.5;
    let s41 = (se.transmission - so.transmission) * 0.5;
    vec![
        s11, s21, s31, s41, s21, s11, s41, s31, s31, s41, s11, s21, s41, s31, s21, s11,
    ]
}

/// Charge per volt on one track for both even (`[0]`) and odd (`[1]`) symmetry modes.
fn coupled_charges<const N: usize>(
    width: f64,
    thickness: f64,
    bottom: f64,
    spacing: f64,
    images: &impl Images<N>,
) -> Option<[[f64; N]; 2]> {
    let x0 = 0.5 * spacing;
    let x1 = x0 + width;
    let corner = 1e-3 * width.min(thickness);
    let across = divide(width, 0.4, &[(0., corner), (width, corner)]);
    let upward = divide(thickness, 0.4, &[(0., corner), (thickness, corner)]);
    let middle = |pair: &[f64]| (0.5 * (pair[0] + pair[1]), 0.5 * (pair[1] - pair[0]));
    let mut panels = Vec::with_capacity(2 * across.len() + 2 * upward.len());
    for pair in across.windows(2) {
        let (dx, half) = middle(pair);
        for y in [bottom, bottom + thickness] {
            panels.push(Panel {
                centre: [x0 + dx, y],
                half,
                upright: false,
            });
        }
    }
    for pair in upward.windows(2) {
        let (dy, half) = middle(pair);
        for x in [x0, x1] {
            panels.push(Panel {
                centre: [x, bottom + dy],
                half,
                upright: true,
            });
        }
    }
    let n = panels.len();
    let stride = n + 1;
    let mut even_sys = [(); N].map(|()| vec![0.; n * stride]);
    let mut odd_sys = [(); N].map(|()| vec![0.; n * stride]);
    for i in 0..n {
        let [x, y] = panels[i].centre;
        for (j, panel) in panels.iter().enumerate() {
            let [px, py] = panel.centre;
            let mut direct = [0.; N];
            let mut mirror = [0.; N];
            images.visit(y, |height, weights| {
                let d_int = panel.log_integral(x, height);
                let m_int = panel.log_integral(-x, height);
                for k in 0..N {
                    direct[k] -= weights[k] * d_int;
                    mirror[k] -= weights[k] * m_int;
                }
            });
            let d_rest = 2. * panel.half * images.remainder(px - x, y, py);
            let m_rest = 2. * panel.half * images.remainder(px + x, y, py);
            for k in 0..N {
                let d = direct[k] + d_rest;
                let m = mirror[k] + m_rest;
                even_sys[k][i * stride + j] = (d + m) / TAU;
                odd_sys[k][i * stride + j] = (d - m) / TAU;
            }
        }
        for k in 0..N {
            even_sys[k][i * stride + n] = 1.;
            odd_sys[k][i * stride + n] = 1.;
        }
    }
    let mut even_q = [0.; N];
    let mut odd_q = [0.; N];
    for k in 0..N {
        let ev = solve(n, &mut even_sys[k])?;
        let od = solve(n, &mut odd_sys[k])?;
        even_q[k] = panels.iter().zip(ev).map(|(p, q)| 2. * p.half * q).sum();
        odd_q[k] = panels.iter().zip(od).map(|(p, q)| 2. * p.half * q).sum();
    }
    Some([even_q, odd_q])
}
