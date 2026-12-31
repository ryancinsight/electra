//! Asymmetric gate-driver, transistor switching-time, lead-time, and ZVS dead-time models.
//!
//! Bridges data-sheet gate-charge and driver timing specifications into worst-case
//! [`EdgeWindowShift`] bounds, [`EdgeCompensation`] lead-time schedules, and
//! [`SwitchingEdges`](crate::transient::power::SwitchingEdges) loss parameters.
use super::super::{CapacitanceCurve, CircuitError};
use super::command::CommandLink;
use super::timeline::{EdgeCompensation, EdgeWindowShift, GateDriver};
use crate::semiconductor::{CurrentSlope, Recovery, TurnOff};
use crate::transient::power::SwitchingEdges;
use crate::transient::{Capacitance, Inductance, ModeError, Time};
use crate::{Dimensionless, ElectricCurrent, ElectricPotential, ElectricalImpedance, Frequency};
use aequitas::systems::si::quantities::{ElectricCharge, Energy, Power};
pub use electra_ac::ibis::SlewRate;

const INTERVAL: CircuitError = CircuitError::Mode(ModeError::Interval);

fn finite_nonneg(v: f64) -> bool {
    v.is_finite() && v >= 0.
}

fn finite_pos(v: f64) -> bool {
    v.is_finite() && v > 0.
}

/// Minimum, typical, and maximum propagation/switching delay corners (`0 <= min <= typ <= max`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DelayCorners {
    /// Fastest corner (minimum delay).
    pub min: Time,
    /// Typical / nominal corner.
    pub typ: Time,
    /// Slowest corner (maximum delay).
    pub max: Time,
}

impl DelayCorners {
    /// Construct and validate delay corners requiring finite `0 <= min <= typ <= max`.
    pub fn new(min: Time, typ: Time, max: Time) -> Result<Self, CircuitError> {
        let corners = Self { min, typ, max };
        corners.validate()?;
        Ok(corners)
    }

    /// Construct symmetric delay corners `[nominal - half_spread, nominal, nominal + half_spread]`.
    ///
    /// Returns an error if either input is non-finite, negative, or `half_spread > nominal`.
    pub fn symmetric(nominal: Time, half_spread: Time) -> Result<Self, CircuitError> {
        let nom = nominal.into_base();
        let half = half_spread.into_base();
        if !(finite_nonneg(nom) && finite_nonneg(half) && half <= nom) {
            return Err(INTERVAL);
        }
        Self::new(
            Time::from_base(nom - half),
            nominal,
            Time::from_base(nom + half),
        )
    }

    /// Construct degenerate corners with zero spread (`min == typ == max == delay`).
    pub fn fixed(delay: Time) -> Result<Self, CircuitError> {
        Self::new(delay, delay, delay)
    }

    /// Zero delay with zero spread.
    #[must_use]
    pub fn zero() -> Self {
        let z = Time::default();
        Self {
            min: z,
            typ: z,
            max: z,
        }
    }

    /// Validate that all three corners are finite and ordered `0 <= min <= typ <= max`.
    pub fn validate(&self) -> Result<(), CircuitError> {
        let [lo, mid, hi] = [self.min, self.typ, self.max].map(Time::into_base);
        if finite_nonneg(lo) && finite_nonneg(mid) && finite_nonneg(hi) && lo <= mid && mid <= hi {
            Ok(())
        } else {
            Err(INTERVAL)
        }
    }

    /// Total corner-to-corner spread `max - min`.
    #[must_use]
    pub fn spread(&self) -> Time {
        self.max - self.min
    }

    /// Minimax midpoint `0.5 * (min + max)`.
    #[must_use]
    pub fn midpoint(&self) -> Time {
        Time::from_base(0.5 * (self.min.into_base() + self.max.into_base()))
    }

    /// Sum two serial delay stages corner-by-corner with finiteness and bound validation.
    pub fn checked_add(&self, other: Self) -> Result<Self, CircuitError> {
        self.validate()?;
        other.validate()?;
        Self::new(
            self.min + other.min,
            self.typ + other.typ,
            self.max + other.max,
        )
    }
}

/// Asymmetric propagation-delay, pulse-width, and output-stage specification of a gate driver.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct DriverTiming {
    /// Turn-on propagation delay corners (`t_PLH`).
    pub prop_on: DelayCorners,
    /// Turn-off propagation delay corners (`t_PHL`).
    pub prop_off: DelayCorners,
    /// Channel-to-channel or part-to-part delay matching skew (`>= 0`).
    pub channel_skew: Time,
    /// Peak-to-peak cycle-to-cycle jitter bound (`>= 0`).
    pub jitter: Time,
    /// Minimum input pulse width guaranteed to propagate (`>= 0`).
    pub min_pulse: Time,
    /// Optional peak gate source current limit (`i_source_max > 0`).
    pub i_source_max: Option<ElectricCurrent>,
    /// Optional peak gate sink current limit (`i_sink_max > 0`).
    pub i_sink_max: Option<ElectricCurrent>,
    /// Internal pull-up driver output resistance (`>= 0`).
    pub r_driver_on: ElectricalImpedance,
    /// Internal pull-down driver output resistance (`>= 0`).
    pub r_driver_off: ElectricalImpedance,
    /// High-level gate drive voltage (`V_drv_on`).
    pub v_drive_on: ElectricPotential,
    /// Low-level gate drive voltage (`V_drv_off < V_drv_on`).
    pub v_drive_off: ElectricPotential,
}

impl DriverTiming {
    /// Construct and validate a gate-driver timing specification.
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        prop_on: DelayCorners,
        prop_off: DelayCorners,
        channel_skew: Time,
        jitter: Time,
        min_pulse: Time,
        v_drive_on: ElectricPotential,
        v_drive_off: ElectricPotential,
        r_driver_on: ElectricalImpedance,
        r_driver_off: ElectricalImpedance,
    ) -> Result<Self, CircuitError> {
        let timing = Self {
            prop_on,
            prop_off,
            channel_skew,
            jitter,
            min_pulse,
            i_source_max: None,
            i_sink_max: None,
            r_driver_on,
            r_driver_off,
            v_drive_on,
            v_drive_off,
        };
        timing.validate()?;
        Ok(timing)
    }

    /// Attach peak gate source and sink current limits (`i_source_max > 0`, `i_sink_max > 0`).
    pub fn with_current_limits(
        mut self,
        i_source_max: ElectricCurrent,
        i_sink_max: ElectricCurrent,
    ) -> Result<Self, CircuitError> {
        if !(finite_pos(i_source_max.into_base()) && finite_pos(i_sink_max.into_base())) {
            return Err(INTERVAL);
        }
        self.i_source_max = Some(i_source_max);
        self.i_sink_max = Some(i_sink_max);
        Ok(self)
    }

    /// Validate all timing and drive-rail fields.
    pub fn validate(&self) -> Result<(), CircuitError> {
        self.prop_on.validate()?;
        self.prop_off.validate()?;
        let ok = finite_nonneg(self.channel_skew.into_base())
            && finite_nonneg(self.jitter.into_base())
            && finite_nonneg(self.min_pulse.into_base())
            && finite_nonneg(self.r_driver_on.into_base())
            && finite_nonneg(self.r_driver_off.into_base())
            && self.v_drive_on.into_base().is_finite()
            && self.v_drive_off.into_base().is_finite()
            && self.v_drive_on > self.v_drive_off
            && self.i_source_max.is_none_or(|i| finite_pos(i.into_base()))
            && self.i_sink_max.is_none_or(|i| finite_pos(i.into_base()));
        if ok { Ok(()) } else { Err(INTERVAL) }
    }

    /// Worst-case shrinkage of a high (ON) pulse:
    /// `(prop_on.max - prop_off.min + jitter).max(0)`.
    #[must_use]
    pub fn on_pulse_shrinkage(&self) -> Time {
        let s =
            self.prop_on.max.into_base() - self.prop_off.min.into_base() + self.jitter.into_base();
        Time::from_base(s.max(0.))
    }

    /// Worst-case shrinkage of a low (OFF) pause:
    /// `(prop_off.max - prop_on.min + jitter).max(0)`.
    #[must_use]
    pub fn off_pause_shrinkage(&self) -> Time {
        let s =
            self.prop_off.max.into_base() - self.prop_on.min.into_base() + self.jitter.into_base();
        Time::from_base(s.max(0.))
    }

    /// Nominal pulse-width distortion `|prop_on.typ - prop_off.typ|`.
    #[must_use]
    pub fn pulse_width_distortion(&self) -> Time {
        Time::from_base((self.prop_on.typ.into_base() - self.prop_off.typ.into_base()).abs())
    }

    /// Conservative symmetric [`GateDriver`] summary compatible with [`Timeline::tight`] and
    /// [`Timeline::brief`].
    #[must_use]
    pub fn to_gate_driver(&self) -> GateDriver {
        let dir = self
            .on_pulse_shrinkage()
            .into_base()
            .max(self.off_pause_shrinkage().into_base());
        GateDriver {
            mismatch: Time::from_base(dir + self.channel_skew.into_base()),
            pulse: self.min_pulse,
        }
    }
}

/// Gate-charge and parasitic switching specification of a power transistor.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct SwitchChargeSpec {
    /// Gate threshold voltage `V_th`.
    pub v_th: ElectricPotential,
    /// Miller plateau voltage `V_plt` (`V_plt > V_th`).
    pub v_plateau: ElectricPotential,
    /// Gate-to-source charge from `V_drv_off` to `V_th` (`Q_gs1 >= 0`).
    pub q_gs1: ElectricCharge,
    /// Gate-to-source charge from `V_th` to `V_plt` (`Q_gs2 >= 0`).
    pub q_gs2: ElectricCharge,
    /// Gate-to-drain (Miller) charge `Q_gd >= 0`.
    pub q_gd: ElectricCharge,
    /// Overdrive gate charge between `V_plt` and `V_drv_on` (`Q_g_post >= 0`), setting `t_d_off`.
    pub q_g_post: ElectricCharge,
    /// Internal gate resistance `R_g_int >= 0`.
    pub r_g_int: ElectricalImpedance,
    /// External turn-on gate resistor `R_g_on >= 0`.
    pub r_g_on: ElectricalImpedance,
    /// External turn-off gate resistor `R_g_off >= 0`.
    pub r_g_off: ElectricalImpedance,
    /// Optional nonlinear output capacitance curve `C_oss(V_ds)`.
    pub c_oss: Option<CapacitanceCurve>,
    /// Optional anti-parallel / body-diode reverse-recovery model.
    pub recovery: Option<Recovery>,
}

/// Computed turn-on/turn-off switching times, gate currents, slew rates, and reverse recovery.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct SwitchingTimes {
    /// Turn-on delay (`V_drv_off -> V_th`).
    pub t_d_on: Time,
    /// Drain current rise time (`V_th -> V_plt`).
    pub t_ri: Time,
    /// Turn-on Miller plateau (drain voltage fall) time.
    pub t_miller_on: Time,
    /// Total turn-on switching overlap time `t_ri + t_miller_on`.
    pub t_r: Time,
    /// Turn-off delay (`V_drv_on -> V_plt`).
    pub t_d_off: Time,
    /// Turn-off Miller plateau (drain voltage rise) time.
    pub t_miller_off: Time,
    /// Drain current fall time (`V_plt -> V_th`).
    pub t_fi: Time,
    /// Total turn-off switching overlap time `t_miller_off + t_fi`.
    pub t_f: Time,
    /// Complementary diode reverse-recovery time (`0` when no recovery model or zero load current).
    pub t_rr: Time,
    /// Complementary diode reverse-recovery charge `Q_rr`.
    pub q_rr: ElectricCharge,
    /// Gate source current during turn-on Miller plateau (honoring `i_source_max`).
    pub i_gate_on: ElectricCurrent,
    /// Gate sink current during turn-off Miller plateau (honoring `i_sink_max`).
    pub i_gate_off: ElectricCurrent,
    /// Drain-source voltage slew rate during turn-on (`V_bus / t_miller_on`), when `t_miller_on > 0`.
    pub dv_dt_on: Option<SlewRate>,
    /// Drain-source voltage slew rate during turn-off (`V_bus / t_miller_off`), when `t_miller_off > 0`.
    pub dv_dt_off: Option<SlewRate>,
    /// Drain current rise rate (`I_load / t_ri`), when `t_ri > 0`.
    pub di_dt_on: Option<CurrentSlope>,
    /// Drain current fall rate (`I_load / t_fi`), when `t_fi > 0`.
    pub di_dt_off: Option<CurrentSlope>,
    /// Detailed Lauritzen-Ma reverse-recovery transient, if computed.
    pub turn_off_recovery: Option<TurnOff>,
    /// Output charge `Q_oss(V_bus)` from [`CapacitanceCurve::stored`], if provided.
    pub q_oss: Option<ElectricCharge>,
    /// Output stored energy `E_oss(V_bus)` from [`CapacitanceCurve::energy`], if provided.
    pub e_oss: Option<Energy>,
}

impl SwitchingTimes {
    /// Total time from gate-driver output edge to turn-on completion (`t_d_on + t_r`).
    #[must_use]
    pub fn total_turn_on(&self) -> Time {
        self.t_d_on + self.t_r
    }

    /// Total time from gate-driver output edge to turn-off completion (`t_d_off + t_f`).
    #[must_use]
    pub fn total_turn_off(&self) -> Time {
        self.t_d_off + self.t_f
    }

    /// Convert into [`SwitchingEdges`] for [`Converter::steady_asymmetric`].
    ///
    /// Uses `(t_r, t_f)` for both switches (or callers may adjust rectifier edges separately)
    /// and attaches `q_rr` and `e_oss` when present.
    pub fn to_switching_edges(
        &self,
        rectifier_turn_on: Time,
        rectifier_turn_off: Time,
    ) -> Result<SwitchingEdges, crate::transient::power::ConverterError> {
        let mut edges =
            SwitchingEdges::new(self.t_r, self.t_f, rectifier_turn_on, rectifier_turn_off)?
                .with_reverse_recovery(self.q_rr, ElectricCharge::default())?;
        if let Some(e_oss) = self.e_oss {
            edges = edges.with_c_oss_energy(e_oss)?;
        }
        Ok(edges)
    }
}

fn gate_current(
    delta_v: f64,
    r_total: f64,
    i_limit: Option<ElectricCurrent>,
) -> Result<f64, CircuitError> {
    if !finite_pos(delta_v) {
        return Err(INTERVAL);
    }
    let unclamped = if r_total > 0. {
        delta_v / r_total
    } else {
        f64::INFINITY
    };
    let clamped = match i_limit {
        Some(lim) => unclamped.min(lim.into_base()),
        None => unclamped,
    };
    if finite_pos(clamped) {
        Ok(clamped)
    } else {
        Err(INTERVAL)
    }
}

impl SwitchChargeSpec {
    /// Construct and validate a gate-charge switching specification.
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        v_th: ElectricPotential,
        v_plateau: ElectricPotential,
        q_gs1: ElectricCharge,
        q_gs2: ElectricCharge,
        q_gd: ElectricCharge,
        r_g_int: ElectricalImpedance,
        r_g_on: ElectricalImpedance,
        r_g_off: ElectricalImpedance,
    ) -> Result<Self, CircuitError> {
        let spec = Self {
            v_th,
            v_plateau,
            q_gs1,
            q_gs2,
            q_gd,
            q_g_post: ElectricCharge::default(),
            r_g_int,
            r_g_on,
            r_g_off,
            c_oss: None,
            recovery: None,
        };
        spec.validate()?;
        Ok(spec)
    }

    /// Set overdrive gate charge `Q_g_post` (`V_plt -> V_drv_on`) governing turn-off delay `t_d_off`.
    pub fn with_post_plateau_charge(
        mut self,
        q_g_post: ElectricCharge,
    ) -> Result<Self, CircuitError> {
        if !finite_nonneg(q_g_post.into_base()) {
            return Err(INTERVAL);
        }
        self.q_g_post = q_g_post;
        Ok(self)
    }

    /// Attach a nonlinear output capacitance curve `C_oss(V_ds)` for `Q_oss` and `E_oss`.
    #[must_use]
    pub fn with_capacitance_curve(mut self, curve: CapacitanceCurve) -> Self {
        self.c_oss = Some(curve);
        self
    }

    /// Attach a Lauritzen-Ma reverse-recovery model for the complementary diode.
    #[must_use]
    pub fn with_recovery(mut self, recovery: Recovery) -> Self {
        self.recovery = Some(recovery);
        self
    }

    /// Validate all transistor gate-charge and gate-resistance parameters.
    pub fn validate(&self) -> Result<(), CircuitError> {
        let v_th = self.v_th.into_base();
        let v_plt = self.v_plateau.into_base();
        let ok = v_th.is_finite()
            && v_plt.is_finite()
            && v_plt > v_th
            && finite_nonneg(self.q_gs1.into_base())
            && finite_nonneg(self.q_gs2.into_base())
            && finite_nonneg(self.q_gd.into_base())
            && finite_nonneg(self.q_g_post.into_base())
            && finite_nonneg(self.r_g_int.into_base())
            && finite_nonneg(self.r_g_on.into_base())
            && finite_nonneg(self.r_g_off.into_base());
        if ok { Ok(()) } else { Err(INTERVAL) }
    }

    /// Stored output charge `Q_oss(v_bus)` if a [`CapacitanceCurve`] is attached.
    #[must_use]
    pub fn q_oss(&self, v_bus: ElectricPotential) -> Option<ElectricCharge> {
        self.c_oss.as_ref().map(|c| c.stored(v_bus))
    }

    /// Stored output energy `E_oss(v_bus)` if a [`CapacitanceCurve`] is attached.
    #[must_use]
    pub fn e_oss(&self, v_bus: ElectricPotential) -> Option<Energy> {
        self.c_oss.as_ref().map(|c| c.energy(v_bus))
    }

    /// Compute piecewise gate-charge switching times, gate currents, slew rates, and optional
    /// reverse recovery for `driver` switching `v_bus` and `i_load`.
    pub fn switching_times(
        &self,
        driver: &DriverTiming,
        v_bus: ElectricPotential,
        i_load: ElectricCurrent,
    ) -> Result<SwitchingTimes, CircuitError> {
        self.validate()?;
        driver.validate()?;
        let v_b = v_bus.into_base();
        let i_l = i_load.into_base();
        if !(finite_pos(v_b) && finite_nonneg(i_l)) {
            return Err(INTERVAL);
        }
        let v_on = driver.v_drive_on.into_base();
        let v_off = driver.v_drive_off.into_base();
        let v_th = self.v_th.into_base();
        let v_plt = self.v_plateau.into_base();
        if !(v_on > v_plt && v_off < v_th) {
            return Err(INTERVAL);
        }

        let r_on =
            driver.r_driver_on.into_base() + self.r_g_on.into_base() + self.r_g_int.into_base();
        let r_off =
            driver.r_driver_off.into_base() + self.r_g_off.into_base() + self.r_g_int.into_base();

        // Turn-on sub-intervals.
        let i_d_on = gate_current(v_on - 0.5 * (v_off + v_th), r_on, driver.i_source_max)?;
        let i_ri = gate_current(v_on - 0.5 * (v_th + v_plt), r_on, driver.i_source_max)?;
        let i_gate_on = gate_current(v_on - v_plt, r_on, driver.i_source_max)?;

        let t_d_on = self.q_gs1.into_base() / i_d_on;
        let t_ri = self.q_gs2.into_base() / i_ri;
        let t_miller_on = self.q_gd.into_base() / i_gate_on;
        let t_r = t_ri + t_miller_on;

        // Turn-off sub-intervals.
        let i_d_off = gate_current(0.5 * (v_on + v_plt) - v_off, r_off, driver.i_sink_max)?;
        let i_gate_off = gate_current(v_plt - v_off, r_off, driver.i_sink_max)?;
        let i_fi = gate_current(0.5 * (v_plt + v_th) - v_off, r_off, driver.i_sink_max)?;

        let t_d_off = self.q_g_post.into_base() / i_d_off;
        let t_miller_off = self.q_gd.into_base() / i_gate_off;
        let t_fi = self.q_gs2.into_base() / i_fi;
        let t_f = t_miller_off + t_fi;

        let dv_dt_on = (t_miller_on > 0.).then(|| SlewRate::from_base(v_b / t_miller_on));
        let dv_dt_off = (t_miller_off > 0.).then(|| SlewRate::from_base(v_b / t_miller_off));
        let di_dt_on = (t_ri > 0. && i_l > 0.).then(|| CurrentSlope::from_base(i_l / t_ri));
        let di_dt_off = (t_fi > 0. && i_l > 0.).then(|| CurrentSlope::from_base(i_l / t_fi));

        let (turn_off_recovery, t_rr, q_rr) = match (self.recovery, di_dt_on) {
            (Some(rec), Some(ramp)) => {
                let toff = rec.turn_off(i_load, ramp).ok_or(INTERVAL)?;
                let trr = toff.time(Dimensionless::from_base(0.1)).unwrap_or_default();
                (Some(toff), trr, toff.charge())
            }
            _ => (None, Time::default(), ElectricCharge::default()),
        };

        Ok(SwitchingTimes {
            t_d_on: Time::from_base(t_d_on),
            t_ri: Time::from_base(t_ri),
            t_miller_on: Time::from_base(t_miller_on),
            t_r: Time::from_base(t_r),
            t_d_off: Time::from_base(t_d_off),
            t_miller_off: Time::from_base(t_miller_off),
            t_fi: Time::from_base(t_fi),
            t_f: Time::from_base(t_f),
            t_rr,
            q_rr,
            i_gate_on: ElectricCurrent::from_base(i_gate_on),
            i_gate_off: ElectricCurrent::from_base(i_gate_off),
            dv_dt_on,
            dv_dt_off,
            di_dt_on,
            di_dt_off,
            turn_off_recovery,
            q_oss: self.q_oss(v_bus),
            e_oss: self.e_oss(v_bus),
        })
    }
}

/// End-to-end turn-on and turn-off propagation delay budget from command to switch conduction.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct LeadTimeBudget {
    /// Turn-on path delay corners (command edge to switch conduction).
    pub on_corners: DelayCorners,
    /// Turn-off path delay corners (command edge to switch off).
    pub off_corners: DelayCorners,
    /// Additional peak-to-peak jitter outside `on_corners` / `off_corners` (`>= 0`).
    pub jitter: Time,
    /// Additional channel-to-channel skew outside `on_corners` / `off_corners` (`>= 0`).
    pub channel_skew: Time,
}

impl LeadTimeBudget {
    /// Construct and validate a lead-time budget from turn-on and turn-off delay corners.
    pub fn new(on_corners: DelayCorners, off_corners: DelayCorners) -> Result<Self, CircuitError> {
        let budget = Self {
            on_corners,
            off_corners,
            jitter: Time::default(),
            channel_skew: Time::default(),
        };
        budget.validate()?;
        Ok(budget)
    }

    /// Attach additional cycle-to-cycle jitter (`>= 0`).
    pub fn with_jitter(mut self, jitter: Time) -> Result<Self, CircuitError> {
        if !finite_nonneg(jitter.into_base()) {
            return Err(INTERVAL);
        }
        self.jitter = jitter;
        Ok(self)
    }

    /// Attach additional channel-to-channel skew (`>= 0`).
    pub fn with_channel_skew(mut self, channel_skew: Time) -> Result<Self, CircuitError> {
        if !finite_nonneg(channel_skew.into_base()) {
            return Err(INTERVAL);
        }
        self.channel_skew = channel_skew;
        Ok(self)
    }

    /// Build a lead-time budget from a [`DriverTiming`] alone (ideal switch).
    pub fn from_driver(driver: &DriverTiming) -> Result<Self, CircuitError> {
        driver.validate()?;
        Ok(Self {
            on_corners: driver.prop_on,
            off_corners: driver.prop_off,
            jitter: driver.jitter,
            channel_skew: driver.channel_skew,
        })
    }

    /// Build an end-to-end lead-time budget combining a [`DriverTiming`] with computed
    /// [`SwitchingTimes`].
    ///
    /// Turn-on conduction can begin as early as `prop_on.min + t_d_on` and completes by
    /// `prop_on.max + t_d_on + t_r`. Turn-off begins at `prop_off.min + t_d_off` and clears
    /// conduction by `prop_off.max + t_d_off + t_f`.
    pub fn from_driver_and_switch(
        driver: &DriverTiming,
        sw: &SwitchingTimes,
    ) -> Result<Self, CircuitError> {
        driver.validate()?;
        let on_corners = DelayCorners::new(
            driver.prop_on.min + sw.t_d_on,
            driver.prop_on.typ + sw.t_d_on + Time::from_base(0.5 * sw.t_r.into_base()),
            driver.prop_on.max + sw.t_d_on + sw.t_r,
        )?;
        let off_corners = DelayCorners::new(
            driver.prop_off.min + sw.t_d_off,
            driver.prop_off.typ + sw.t_d_off + Time::from_base(0.5 * sw.t_f.into_base()),
            driver.prop_off.max + sw.t_d_off + sw.t_f,
        )?;
        Ok(Self {
            on_corners,
            off_corners,
            jitter: driver.jitter,
            channel_skew: driver.channel_skew,
        })
    }

    /// Validate corners, jitter, and skew.
    pub fn validate(&self) -> Result<(), CircuitError> {
        self.on_corners.validate()?;
        self.off_corners.validate()?;
        if finite_nonneg(self.jitter.into_base()) && finite_nonneg(self.channel_skew.into_base()) {
            Ok(())
        } else {
            Err(INTERVAL)
        }
    }

    /// Cascade two serial lead-time stages (e.g. isolator + gate driver).
    pub fn checked_add(&self, other: Self) -> Result<Self, CircuitError> {
        self.validate()?;
        other.validate()?;
        let on_corners = self.on_corners.checked_add(other.on_corners)?;
        let off_corners = self.off_corners.checked_add(other.off_corners)?;
        let jitter = self.jitter + other.jitter;
        let channel_skew = self.channel_skew + other.channel_skew;
        let budget = Self {
            on_corners,
            off_corners,
            jitter,
            channel_skew,
        };
        budget.validate()?;
        Ok(budget)
    }

    /// Earliest raw conduction onset `on_corners.min - 0.5 * (jitter + channel_skew)` (clamped >= 0).
    fn on_min_raw(&self) -> f64 {
        let half_var = 0.5 * (self.jitter.into_base() + self.channel_skew.into_base());
        (self.on_corners.min.into_base() - half_var).max(0.)
    }

    /// Latest conduction end `off_corners.max + 0.5 * (jitter + channel_skew)`.
    fn off_max_raw(&self) -> f64 {
        let half_var = 0.5 * (self.jitter.into_base() + self.channel_skew.into_base());
        self.off_corners.max.into_base() + half_var
    }

    /// Minimax optimal lead-time pre-compensation advancing turn-on by `on_mid` and turn-off
    /// by `off_mid`.
    #[must_use]
    pub fn compensation(&self) -> EdgeCompensation {
        EdgeCompensation {
            advance_on: self.on_corners.midpoint(),
            advance_off: self.off_corners.midpoint(),
        }
    }

    /// Worst-case conduction envelope shift `(+on_min_raw, +off_max)` for an uncompensated
    /// command timeline.
    #[must_use]
    pub fn command_conduction_bounds(&self) -> EdgeWindowShift {
        EdgeWindowShift {
            on_shift: Time::from_base(self.on_min_raw()),
            off_shift: Time::from_base(self.off_max_raw()),
        }
    }

    /// Residual worst-case conduction uncertainty after midpoint pre-compensation:
    /// `(-(on_mid - on_min_raw).max(0), +(off_max - off_mid).max(0))`.
    ///
    /// Applying [`Self::command_conduction_bounds`] to `timeline.precompensated(|_| budget.compensation())`
    /// produces the same worst-case conduction intervals as applying `precompensated_uncertainty()`
    /// to the nominal `timeline`.
    #[must_use]
    pub fn precompensated_uncertainty(&self) -> EdgeWindowShift {
        let on_mid = self.on_corners.midpoint().into_base();
        let off_mid = self.off_corners.midpoint().into_base();
        let early = (on_mid - self.on_min_raw()).max(0.);
        let late = (self.off_max_raw() - off_mid).max(0.);
        EdgeWindowShift {
            on_shift: Time::from_base(-early),
            off_shift: Time::from_base(late),
        }
    }

    /// Total command lead time `link.frame + max(on_max, off_max)` needed ahead of a target
    /// switching instant for a command transmitted over `link`.
    pub fn required_command_lead(&self, link: &CommandLink) -> Result<Time, CircuitError> {
        self.validate()?;
        let frame = link.frame.into_base();
        if !finite_nonneg(frame) {
            return Err(INTERVAL);
        }
        let half_var = 0.5 * (self.jitter.into_base() + self.channel_skew.into_base());
        let max_delay = (self.on_corners.max.into_base() + half_var).max(self.off_max_raw());
        let total = frame + max_delay;
        if total.is_finite() {
            Ok(Time::from_base(total))
        } else {
            Err(INTERVAL)
        }
    }
}

/// Switched-node capacitance model for ZVS transition calculation.
#[derive(Clone, Debug, PartialEq)]
enum NodeCapacitance {
    Linear(Capacitance),
    Curve(CapacitanceCurve),
}

impl NodeCapacitance {
    fn charge_and_energy(&self, v_bus: ElectricPotential) -> Result<(f64, f64), CircuitError> {
        let v = v_bus.into_base();
        match self {
            Self::Linear(c) => {
                let cf = c.into_base();
                if !finite_pos(cf) {
                    return Err(INTERVAL);
                }
                Ok((cf * v, 0.5 * cf * v * v))
            }
            Self::Curve(curve) => {
                let q = curve.stored(v_bus).into_base();
                let e = curve.energy(v_bus).into_base();
                if !(finite_pos(q) && finite_nonneg(e)) {
                    return Err(INTERVAL);
                }
                Ok((q, e))
            }
        }
    }
}

/// Specification of a zero-voltage-switching (ZVS) half-bridge node transition.
///
/// Supports both constant-current commutation (`inductance == None`) and resonant LC
/// commutation (`inductance == Some(L)` with effective series drive voltage `v_drive`,
/// where `v_drive = 0` is an unloaded LC tank and `0 < v_drive < v_bus` models a buck
/// output voltage).
#[derive(Clone, Debug, PartialEq)]
pub struct ZvsTransitionSpec {
    v_bus: ElectricPotential,
    i_initial: ElectricCurrent,
    capacitance: NodeCapacitance,
    inductance: Option<Inductance>,
    v_drive: ElectricPotential,
}

/// Result of evaluating a [`ZvsTransitionSpec`].
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct ZvsTransitionResult {
    /// True when the node reaches `v_bus` (full ZVS achieved).
    pub achieved: bool,
    /// Time required for the switched node to traverse `0 -> v_bus`, when ZVS is achieved.
    pub t_zvs: Option<Time>,
    /// Commutating inductor current remaining at `t_zvs`, when ZVS is achieved.
    pub i_at_zvs: Option<ElectricCurrent>,
    /// Maximum dead time before resonant inductor current reverses and loses ZVS (`None` for
    /// ideal constant-current commutation or when ZVS is not achieved).
    pub t_zvs_max: Option<Time>,
    /// Peak node voltage reached during the free transition (`>= v_bus` when ZVS is achieved).
    pub v_peak: ElectricPotential,
    /// Remaining voltage switched hard when ZVS is missed (`0` when ZVS is achieved).
    pub residual_voltage: ElectricPotential,
    /// Hard-switching capacitive energy dissipated at turn-on (`0` when ZVS is achieved).
    pub hard_switch_energy: Energy,
}

impl ZvsTransitionSpec {
    /// Constant-current ZVS transition across `v_bus` with linear switched-node capacitance `c_node`.
    pub fn constant_current(
        v_bus: ElectricPotential,
        i_comm: ElectricCurrent,
        c_node: Capacitance,
    ) -> Result<Self, CircuitError> {
        if !(finite_pos(v_bus.into_base())
            && finite_pos(i_comm.into_base())
            && finite_pos(c_node.into_base()))
        {
            return Err(INTERVAL);
        }
        Ok(Self {
            v_bus,
            i_initial: i_comm,
            capacitance: NodeCapacitance::Linear(c_node),
            inductance: None,
            v_drive: ElectricPotential::default(),
        })
    }

    /// Constant-current ZVS transition using a nonlinear [`CapacitanceCurve`] (integrating total
    /// charge via [`CapacitanceCurve::stored`]).
    pub fn constant_current_curve(
        v_bus: ElectricPotential,
        i_comm: ElectricCurrent,
        c_node: CapacitanceCurve,
    ) -> Result<Self, CircuitError> {
        if !(finite_pos(v_bus.into_base()) && finite_pos(i_comm.into_base())) {
            return Err(INTERVAL);
        }
        let spec = Self {
            v_bus,
            i_initial: i_comm,
            capacitance: NodeCapacitance::Curve(c_node),
            inductance: None,
            v_drive: ElectricPotential::default(),
        };
        let _ = spec.capacitance.charge_and_energy(v_bus)?;
        Ok(spec)
    }

    /// Resonant LC ZVS transition with commutating inductance `l_res`, linear capacitance `c_node`,
    /// initial current `i_initial >= 0`, and effective series drive voltage `0 <= v_drive < v_bus`.
    pub fn resonant_lc(
        v_bus: ElectricPotential,
        i_initial: ElectricCurrent,
        l_res: Inductance,
        c_node: Capacitance,
        v_drive: ElectricPotential,
    ) -> Result<Self, CircuitError> {
        let vb = v_bus.into_base();
        let vd = v_drive.into_base();
        if !(finite_pos(vb)
            && finite_nonneg(i_initial.into_base())
            && finite_pos(l_res.into_base())
            && finite_pos(c_node.into_base())
            && finite_nonneg(vd)
            && vd < vb
            && (i_initial.into_base() > 0. || vd > 0.))
        {
            return Err(INTERVAL);
        }
        Ok(Self {
            v_bus,
            i_initial,
            capacitance: NodeCapacitance::Linear(c_node),
            inductance: Some(l_res),
            v_drive,
        })
    }

    /// Resonant LC ZVS transition using a nonlinear [`CapacitanceCurve`] with exact piecewise
    /// energy-conservation integration over the curve's stored charge `Q(V)` and energy `E(V)`.
    pub fn resonant_lc_curve(
        v_bus: ElectricPotential,
        i_initial: ElectricCurrent,
        l_res: Inductance,
        c_node: CapacitanceCurve,
        v_drive: ElectricPotential,
    ) -> Result<Self, CircuitError> {
        let vb = v_bus.into_base();
        let vd = v_drive.into_base();
        if !(finite_pos(vb)
            && finite_nonneg(i_initial.into_base())
            && finite_pos(l_res.into_base())
            && finite_nonneg(vd)
            && vd < vb
            && (i_initial.into_base() > 0. || vd > 0.))
        {
            return Err(INTERVAL);
        }
        let spec = Self {
            v_bus,
            i_initial,
            capacitance: NodeCapacitance::Curve(c_node),
            inductance: Some(l_res),
            v_drive,
        };
        let _ = spec.capacitance.charge_and_energy(v_bus)?;
        Ok(spec)
    }

    /// Evaluate ZVS feasibility, transition time `t_zvs`, remaining current `I(t_zvs)`,
    /// reversal limit `t_zvs_max`, and hard-switching residual energy on miss.
    pub fn evaluate(&self) -> Result<ZvsTransitionResult, CircuitError> {
        let v_bus = self.v_bus.into_base();
        let i0 = self.i_initial.into_base();
        let (q_node, e_node) = self.capacitance.charge_and_energy(self.v_bus)?;

        let Some(l_res) = self.inductance else {
            // Constant-current ZVS.
            let t_zvs = q_node / i0;
            return Ok(ZvsTransitionResult {
                achieved: true,
                t_zvs: Some(Time::from_base(t_zvs)),
                i_at_zvs: Some(self.i_initial),
                t_zvs_max: None,
                v_peak: self.v_bus,
                residual_voltage: ElectricPotential::default(),
                hard_switch_energy: Energy::default(),
            });
        };

        let l = l_res.into_base();
        let v_eq = self.v_drive.into_base();
        let dv_need = v_bus - v_eq;

        match &self.capacitance {
            NodeCapacitance::Linear(c_lin) => {
                let c_eq = c_lin.into_base();
                let omega0 = (l * c_eq).sqrt().recip();
                let z0 = (l / c_eq).sqrt();
                let amp = v_eq.hypot(i0 * z0);
                let v_peak = v_eq + amp;

                if dv_need > amp {
                    let residual = v_bus - v_peak;
                    let hard_e = 0.5 * c_eq * residual * residual;
                    return Ok(ZvsTransitionResult {
                        achieved: false,
                        t_zvs: None,
                        i_at_zvs: None,
                        t_zvs_max: None,
                        v_peak: ElectricPotential::from_base(v_peak),
                        residual_voltage: ElectricPotential::from_base(residual),
                        hard_switch_energy: Energy::from_base(hard_e),
                    });
                }

                let phi = v_eq.atan2(i0 * z0);
                let ratio = (dv_need / amp).clamp(-1., 1.);
                let theta = phi + ratio.asin();
                let t_zvs = theta / omega0;
                let i_at_zvs = ((amp * amp - dv_need * dv_need).max(0.)).sqrt() / z0;
                // After body-diode clamping at v_bus, L di/dt = v_eq - v_bus < 0 until i reaches 0.
                let t_clamp = l * i_at_zvs / dv_need;
                let t_zvs_max = t_zvs + t_clamp;

                Ok(ZvsTransitionResult {
                    achieved: true,
                    t_zvs: Some(Time::from_base(t_zvs)),
                    i_at_zvs: Some(ElectricCurrent::from_base(i_at_zvs)),
                    t_zvs_max: Some(Time::from_base(t_zvs_max)),
                    v_peak: ElectricPotential::from_base(v_peak),
                    residual_voltage: ElectricPotential::default(),
                    hard_switch_energy: Energy::default(),
                })
            }
            NodeCapacitance::Curve(curve) => {
                // Exact energy conservation along lossless nonlinear LC trajectory:
                //   W(v) = 1/2 L i(v)^2 = 1/2 L i0^2 + v_eq * Q(v) - E(v).
                // Since W'(v) = C(v) * (v_eq - v), W increases on [0, v_eq] and decreases on
                // [v_eq, v_bus], so ZVS is achieved iff W(v_bus) >= 0.
                let w_init = 0.5 * l * i0 * i0;
                let energy_at = |v: f64| -> f64 {
                    let vp = ElectricPotential::from_base(v);
                    w_init + v_eq * curve.stored(vp).into_base() - curve.energy(vp).into_base()
                };
                let w_bus = w_init + v_eq * q_node - e_node;
                let segs = curve.segments(0.0, v_bus);

                if w_bus < 0.0 {
                    // Find the exact piece where W(v) crosses 0 (must lie in [v_eq, v_bus]).
                    let mut v_peak = v_eq;
                    for &(va, vb, c_k) in &segs {
                        if vb <= v_eq {
                            continue;
                        }
                        let lo = va.max(v_eq);
                        let w_lo = energy_at(lo);
                        let w_hi = energy_at(vb);
                        if w_lo >= 0.0 && w_hi <= 0.0 {
                            let i_lo = (2.0 * w_lo / l).sqrt();
                            let z_k = (l / c_k).sqrt();
                            let amp_k = (lo - v_eq).hypot(i_lo * z_k);
                            v_peak = (v_eq + amp_k).clamp(lo, vb);
                            break;
                        }
                    }
                    let residual = (v_bus - v_peak).max(0.0);
                    let vp = ElectricPotential::from_base(v_peak);
                    let q_peak = curve.stored(vp).into_base();
                    let e_peak = curve.energy(vp).into_base();
                    // Exact energy dissipated charging C_oss from v_peak to v_bus from rail v_bus.
                    let hard_e = (v_bus * (q_node - q_peak) - (e_node - e_peak)).max(0.0);
                    return Ok(ZvsTransitionResult {
                        achieved: false,
                        t_zvs: None,
                        i_at_zvs: None,
                        t_zvs_max: None,
                        v_peak: ElectricPotential::from_base(v_peak),
                        residual_voltage: ElectricPotential::from_base(residual),
                        hard_switch_energy: Energy::from_base(hard_e),
                    });
                }

                // Exact piecewise closed-form LC transition time across [0, v_bus].
                let mut t_zvs = 0.0_f64;
                for &(va, vb, c_k) in &segs {
                    let w_a = energy_at(va).max(0.0);
                    let i_a = (2.0 * w_a / l).sqrt();
                    let z_k = (l / c_k).sqrt();
                    let omega_k = (l * c_k).sqrt().recip();
                    let u_a = va - v_eq;
                    let y_a = i_a * z_k;
                    let amp_k = u_a.hypot(y_a);
                    if amp_k > 0.0 {
                        let alpha_a = u_a.atan2(y_a);
                        let alpha_b = ((vb - v_eq) / amp_k).clamp(-1.0, 1.0).asin();
                        t_zvs += (alpha_b - alpha_a).max(0.0) / omega_k;
                    }
                }
                let i_at_zvs = (2.0 * w_bus / l).sqrt();
                let t_clamp = l * i_at_zvs / dv_need;
                let t_zvs_max = t_zvs + t_clamp;

                // Exact unclamped peak voltage >= v_bus along pieces above v_bus.
                let mut v_peak = v_bus;
                for (va, vb, c_k) in curve.segments_above(v_bus) {
                    let w_a = energy_at(va).max(0.0);
                    let i_a = (2.0 * w_a / l).sqrt();
                    let z_k = (l / c_k).sqrt();
                    let amp_k = (va - v_eq).hypot(i_a * z_k);
                    let candidate = v_eq + amp_k;
                    if !vb.is_finite() || candidate <= vb {
                        v_peak = candidate.max(v_bus);
                        break;
                    }
                    v_peak = vb;
                }

                Ok(ZvsTransitionResult {
                    achieved: true,
                    t_zvs: Some(Time::from_base(t_zvs)),
                    i_at_zvs: Some(ElectricCurrent::from_base(i_at_zvs)),
                    t_zvs_max: Some(Time::from_base(t_zvs_max)),
                    v_peak: ElectricPotential::from_base(v_peak),
                    residual_voltage: ElectricPotential::default(),
                    hard_switch_energy: Energy::default(),
                })
            }
        }
    }
}

/// Shoot-through, reverse-recovery, ZVS, and body-diode loss budget for one half-bridge dead time.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct DeadTimeBudget {
    /// Minimum commanded dead time preventing shoot-through across all corners (without `t_rr`).
    pub t_dead_min: Time,
    /// Minimum commanded dead time after midpoint lead-time pre-compensation (without `t_rr`).
    pub t_dead_min_precompensated: Time,
    /// Minimum commanded dead time including reverse-recovery time `t_rr`.
    pub t_dead_min_with_rr: Time,
    /// Recommended optimal commanded dead time balancing shoot-through immunity and ZVS.
    pub t_dead_opt: Time,
    /// Nominal propagation asymmetry `off_typ - on_typ` (positive shortens actual dead time).
    pub nominal_asymmetry: Time,
    /// Optional ZVS transition evaluation used to compute `t_dead_opt` and body-diode loss.
    pub zvs: Option<ZvsTransitionResult>,
}

impl DeadTimeBudget {
    /// Compute dead-time bounds for a transition where `off_budget` turns off and `on_budget`
    /// turns on.
    pub fn new(
        off_budget: &LeadTimeBudget,
        on_budget: &LeadTimeBudget,
        safety_margin: Time,
        t_rr: Time,
        zvs: Option<ZvsTransitionResult>,
    ) -> Result<Self, CircuitError> {
        off_budget.validate()?;
        on_budget.validate()?;
        let margin = safety_margin.into_base();
        let rr = t_rr.into_base();
        if !(finite_nonneg(margin) && finite_nonneg(rr)) {
            return Err(INTERVAL);
        }
        if let Some(z) = zvs
            && z.t_zvs.is_some_and(|t| !finite_nonneg(t.into_base()))
        {
            return Err(INTERVAL);
        }

        let off_shift = off_budget.command_conduction_bounds().off_shift.into_base();
        let on_shift = on_budget.command_conduction_bounds().on_shift.into_base();
        let t_dead_min = (off_shift - on_shift + margin).max(0.);

        let off_unc = off_budget
            .precompensated_uncertainty()
            .off_shift
            .into_base();
        let on_unc = on_budget.precompensated_uncertainty().on_shift.into_base();
        // on_unc is <= 0; effective gap is t_dead + on_unc - off_unc >= margin.
        let t_dead_min_precomp = (off_unc - on_unc + margin).max(0.);

        let t_dead_min_with_rr = t_dead_min + rr;
        let nom_asym =
            off_budget.off_corners.typ.into_base() - on_budget.on_corners.typ.into_base();

        let t_dead_opt = match zvs.and_then(|z| z.t_zvs) {
            Some(tzvs) => {
                let zvs_cmd = (tzvs.into_base() + nom_asym).max(0.);
                t_dead_min.max(zvs_cmd)
            }
            None => t_dead_min,
        };

        Ok(Self {
            t_dead_min: Time::from_base(t_dead_min),
            t_dead_min_precompensated: Time::from_base(t_dead_min_precomp),
            t_dead_min_with_rr: Time::from_base(t_dead_min_with_rr),
            t_dead_opt: Time::from_base(t_dead_opt),
            nominal_asymmetry: Time::from_base(nom_asym),
            zvs,
        })
    }

    /// Nominal effective dead time seen at the switch terminals (`(commanded - nominal_asymmetry).max(0)`).
    #[must_use]
    pub fn effective_dead_time(&self, commanded_dead_time: Time) -> Time {
        Time::from_base(
            (commanded_dead_time.into_base() - self.nominal_asymmetry.into_base()).max(0.),
        )
    }

    /// Body-diode conduction loss `P_bd` for one transition per switching cycle at `f_sw`.
    ///
    /// Excess dead time after ZVS completion conducts through the body diode at forward drop
    /// `v_body`. When resonant LC `zvs` data is present, integrates the linear inductor current
    /// decay from `I(t_zvs)` to zero over `t_zvs_max - t_zvs`.
    pub fn body_diode_loss(
        &self,
        commanded_dead_time: Time,
        v_body: ElectricPotential,
        i_comm: ElectricCurrent,
        f_sw: Frequency,
    ) -> Result<Power, CircuitError> {
        let td_cmd = commanded_dead_time.into_base();
        let vf = v_body.into_base();
        let ic = i_comm.into_base();
        let f = f_sw.into_base();
        if !(finite_nonneg(td_cmd) && finite_nonneg(vf) && finite_nonneg(ic) && finite_nonneg(f)) {
            return Err(INTERVAL);
        }
        let t_eff = self.effective_dead_time(commanded_dead_time).into_base();
        let loss = match self.zvs {
            Some(z) if z.achieved => {
                let t_zvs = z.t_zvs.unwrap_or_default().into_base();
                let t_bd = (t_eff - t_zvs).max(0.);
                if t_bd == 0. {
                    0.
                } else if let (Some(i_zvs), Some(t_max)) = (z.i_at_zvs, z.t_zvs_max) {
                    let i0 = i_zvs.into_base();
                    let t_clamp = (t_max.into_base() - t_zvs).max(0.);
                    if t_clamp <= 0. || i0 <= 0. {
                        0.
                    } else {
                        let t_cond = t_bd.min(t_clamp);
                        let i_avg = i0 * (1. - 0.5 * (t_cond / t_clamp));
                        vf * i_avg * t_cond * f
                    }
                } else {
                    vf * ic * t_bd * f
                }
            }
            _ => vf * ic * t_eff * f,
        };
        Ok(Power::from_base(loss))
    }
}

#[cfg(doc)]
use super::timeline::Timeline;
#[cfg(doc)]
use crate::transient::power::Converter;
