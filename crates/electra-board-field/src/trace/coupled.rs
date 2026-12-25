//! Coupled two-trace even/odd mode capacitance, inductance, and crosstalk.
use super::{
    Bar, SeriesLoop, ShuntSection, TraceError, positive,
    shunt::{Stripline, charges},
};
use electra_ac::{
    Capacitance, Complex64, Dimensionless, ElectricConductance, ElectricalImpedance, Frequency,
    Inductance, Length, Time,
    conductor::Metal,
    interconnect::{Line, TwoPort},
    touchstone::TouchstoneNP,
};

/// Signs of the mirror image in the even and the odd mode.
const SIGNS: [f64; 2] = [1., -1.];

/// Even- and odd-mode loop impedance of a symmetric pair of identical tracks, per track.
///
/// The current distribution of both tracks and of the returns is solved for each mode, so it
/// holds the proximity effect between the tracks. The returns of the odd mode carry no net
/// current: each track is the return of the other, and only the field drives current in the
/// planes.
#[derive(Clone, Debug)]
pub struct CoupledSeries {
    /// Loop of one track with its half of the returns, both tracks at the same current.
    pub even: SeriesLoop,
    /// Half of the loop through both tracks, at opposite currents.
    pub odd: SeriesLoop,
}

impl CoupledSeries {
    /// Solve the cross section of two tracks with `spacing` between their edges. The returns are
    /// centred between the tracks, see [`SeriesLoop::new`].
    pub fn new(
        track: Bar,
        spacing: Length,
        returns: &[Bar],
        metal: Metal,
        highest: Frequency,
    ) -> Result<Self, TraceError> {
        let gap = spacing.into_base();
        if !positive(gap) {
            return Err(TraceError::Geometry);
        }
        let mut rects = vec![track.rect().beside(gap)];
        rects.extend(returns.iter().map(Bar::rect));
        let [even, odd] = SeriesLoop::solve(&rects, SIGNS, metal, highest)?;
        Ok(Self { even, odd })
    }
}

/// Lossy lines of both modes of a pair, per track.
#[derive(Clone, Copy, Debug)]
pub struct CoupledLine {
    /// Line of one track while both carry the same signal.
    pub even: Line,
    /// Line of one track while both carry opposite signals.
    pub odd: Line,
}

/// Quasi-static even- and odd-mode solution of a symmetric pair of identical rectangular tracks.
///
/// The planes are ideal and much wider than the pair. The formulation is that of
/// [`ShuntSection`], with the charge of the second track as the mirror image of the first. Lines
/// with losses need the current distribution of the same mode, see [`line`](Self::line).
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
        let [even, odd] = ShuntSection::over_plane(rect.beside(gap), height, relative, SIGNS)?;
        Ok(Self {
            even: ShuntSection::on_substrate(even)?,
            odd: ShuntSection::on_substrate(odd)?,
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
        let spacing = below + rect.thickness + above;
        let [[even_v], [odd_v]] = charges(rect.beside(gap), below, &Stripline { spacing }, SIGNS)
            .ok_or(TraceError::DynamicRange)?;
        Ok(Self {
            even: ShuntSection::assemble(even_v, even_v * relative, 1.)?,
            odd: ShuntSection::assemble(odd_v, odd_v * relative, 1.)?,
        })
    }

    /// Lossy lines of both modes at one frequency, see [`ShuntSection::line`].
    ///
    /// `series` must describe the same pair and planes.
    pub fn line(
        &self,
        series: &CoupledSeries,
        loss_tangent: Dimensionless,
        length: Length,
        frequency: Frequency,
    ) -> Option<CoupledLine> {
        let line =
            |shunt: &ShuntSection, series| shunt.line(series, loss_tangent, length, frequency);
        Some(CoupledLine {
            even: line(&self.even, &series.even)?,
            odd: line(&self.odd, &series.odd)?,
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

    /// Near-end crosstalk of a coupled length that is longer than half of the edge, with both
    /// tracks matched to `√(Z_even Z_odd)`.
    ///
    /// Equal to `(√Z_even - √Z_odd) / (√Z_even + √Z_odd)`, which is `(k_L + k_C) / 4` for weak
    /// coupling.
    #[must_use]
    pub fn near_end_crosstalk(&self) -> Dimensionless {
        let [even, odd] =
            [&self.even, &self.odd].map(|mode| mode.characteristic_impedance().into_base().sqrt());
        Dimensionless::from_base((even - odd) / (even + odd))
    }

    /// Peak far-end crosstalk of a linear edge from 0 to 100 % in `rise_time`, without losses and
    /// reflections: `0.5 (t_odd - t_even) / rise_time`, at most half of the edge.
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
        Ok(Dimensionless::from_base(
            0.5 * ((to - te) / tr).clamp(-1., 1.),
        ))
    }

    /// Scattering parameters of the pair without losses, with ports 1 and 2 at the ends of the
    /// first track and ports 3 and 4 at those of the second, port 3 beside port 1.
    pub fn to_touchstone_4p(
        &self,
        length: Length,
        frequencies: &[Frequency],
        reference: ElectricalImpedance,
    ) -> Result<TouchstoneNP, TraceError> {
        let l = length.into_base();
        if !l.is_finite() || l < 0. {
            return Err(TraceError::Geometry);
        }
        let line = |mode: &ShuntSection| {
            Line::new(
                ElectricalImpedance::default(),
                Inductance::from_base(mode.external_inductance_per_length.into_base() * l),
                ElectricConductance::default(),
                Capacitance::from_base(mode.capacitance_per_length.into_base() * l),
            )
            .ok_or(TraceError::DynamicRange)
        };
        let pair = CoupledLine {
            even: line(&self.even)?,
            odd: line(&self.odd)?,
        };
        scattering(frequencies, reference, |_| Ok(pair))
    }

    /// Scattering parameters of the pair with the losses of its conductors and its dielectric.
    /// The ports are those of [`to_touchstone_4p`](Self::to_touchstone_4p).
    ///
    /// `series` must describe the same pair and planes, and resolve every frequency.
    pub fn to_lossy_touchstone_4p(
        &self,
        series: &CoupledSeries,
        loss_tangent: Dimensionless,
        length: Length,
        frequencies: &[Frequency],
        reference: ElectricalImpedance,
    ) -> Result<TouchstoneNP, TraceError> {
        scattering(frequencies, reference, |frequency| {
            self.line(series, loss_tangent, length, frequency)
                .ok_or(TraceError::Resolution)
        })
    }
}

/// Table of four ports from the lines of both modes.
fn scattering(
    frequencies: &[Frequency],
    reference: ElectricalImpedance,
    line: impl Fn(Frequency) -> Result<CoupledLine, TraceError>,
) -> Result<TouchstoneNP, TraceError> {
    if frequencies.is_empty() {
        return Err(TraceError::Geometry);
    }
    let point = |&frequency: &Frequency| {
        let line = line(frequency)?;
        let mode = |mode: Line| {
            mode.at(frequency, reference)
                .ok_or(TraceError::DynamicRange)
        };
        Ok((frequency, four_ports(mode(line.even)?, mode(line.odd)?)))
    };
    Ok(TouchstoneNP {
        ports: 4,
        references: vec![reference; 4],
        points: frequencies.iter().map(point).collect::<Result<_, _>>()?,
    })
}

/// Scattering matrix of both tracks by rows. Half of the sum of the modes is on the same track,
/// and half of their difference is on the other.
fn four_ports(even: TwoPort, odd: TwoPort) -> Vec<Complex64> {
    let near = [
        (even.reflection + odd.reflection) * 0.5,
        (even.transmission + odd.transmission) * 0.5,
    ];
    let far = [
        (even.reflection - odd.reflection) * 0.5,
        (even.transmission - odd.transmission) * 0.5,
    ];
    let ports = (0..4).flat_map(|row| (0..4).map(move |column| (row, column)));
    ports
        .map(|(row, column)| {
            let track = if row / 2 == column / 2 { near } else { far };
            track[(row + column) % 2]
        })
        .collect()
}
