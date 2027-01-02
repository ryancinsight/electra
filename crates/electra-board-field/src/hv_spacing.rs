//! Standards-grade high-voltage spacing: IPC-2221B Table 6-1 (all columns), IEC 60664-1
//! insulation coordination (clearance, creepage, altitude) and IEC 60601-1 medical MOOP/MOPP
//! spacing, plus slot-aware surface creepage.
//!
//! Standards and their classification axes are zero-sized marker types ([`Ipc2221B`],
//! [`Iec60664`], [`Iec60601`], [`Pd1`]..[`Pd3`], [`GroupI`]..[`GroupIiib`], [`OneMoop`]..
//! [`TwoMopp`]), so a rule set is chosen at compile time and monomorphized. Runtime enums exist
//! only for data-driven callers such as net-class tables.
//!
//! Every table is a `const` array; lookups allocate nothing.
use aequitas::systems::si::{
    quantities::{Dimensionless, ElectricFieldStrength, ElectricPotential, Length},
    units::{Millimeter, Volt, VoltPerMeter},
};
use electra_board::geom::{Nm, Point, dist_seg_seg_nm, point_in_polygon, segments_cross};
use std::marker::PhantomData;

// ---------------------------------------------------------------------------------------------
// Local typed stand-ins for units that arrive with aequitas#325.
// ---------------------------------------------------------------------------------------------

/// TODO(aequitas#325): replace with the aequitas `Mil`/`Thou` length unit (1 mil = 25.4 µm exactly).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Mil;

impl Mil {
    /// Metres per mil, exact.
    pub const METRES: f64 = 25.4e-6;

    /// Convert a length to mil.
    #[must_use]
    pub fn of(length: Length) -> f64 {
        length.into_base() / Self::METRES
    }

    /// Length of `mil` mil.
    #[must_use]
    pub fn length(mil: f64) -> Length {
        Length::from_base(mil * Self::METRES)
    }
}

/// TODO(aequitas#325): replace with the aequitas `V/mm` / `kV/mm` electric-field units.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct VoltPerMillimeter;

impl VoltPerMillimeter {
    /// Express an electric field strength in V/mm.
    #[must_use]
    pub fn of(field: ElectricFieldStrength) -> f64 {
        field.in_unit::<VoltPerMeter>() / 1000.0
    }

    /// Field strength of `v_per_mm` V/mm.
    #[must_use]
    pub fn field(v_per_mm: f64) -> ElectricFieldStrength {
        ElectricFieldStrength::from_unit::<VoltPerMeter>(v_per_mm * 1000.0)
    }
}

#[inline]
fn mm(v: f64) -> Length {
    Length::from_unit::<Millimeter>(v)
}

// ---------------------------------------------------------------------------------------------
// IPC-2221B Table 6-1
// ---------------------------------------------------------------------------------------------

/// Column of IPC-2221B Table 6-1 "Electrical Conductor Spacing".
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Ipc2221Column {
    /// B1 — internal conductors.
    B1,
    /// B2 — external conductors, uncoated, sea level to 3050 m.
    B2,
    /// B3 — external conductors, uncoated, over 3050 m.
    B3,
    /// B4 — external conductors, with permanent polymer coating (any elevation).
    B4,
    /// A5 — external conductors, with conformal coating over assembly (any elevation).
    A5,
    /// A6 — external component lead/termination, uncoated.
    A6,
    /// A7 — external component lead/termination, with conformal coating.
    A7,
}

impl Ipc2221Column {
    const fn index(self) -> usize {
        match self {
            Self::B1 => 0,
            Self::B2 => 1,
            Self::B3 => 2,
            Self::B4 => 3,
            Self::A5 => 4,
            Self::A6 => 5,
            Self::A7 => 6,
        }
    }
}

/// Zero-sized marker for the IPC-2221B rule set.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Ipc2221B;

/// IPC-2221B Table 6-1 row upper limits (V DC or AC peak), inclusive.
const IPC_ROW_TOPS: [f64; 9] = [15., 30., 50., 100., 150., 170., 250., 300., 500.];

/// IPC-2221B Table 6-1 minimum spacing in mm, rows × columns [B1, B2, B3, B4, A5, A6, A7].
///
/// Source: IPC-2221B Table 6-1, as reproduced by the bildr.org IPC-2221 calculator; B1/B2/B4
/// cross-checked against pcbeditor.com and pcb-tools.cn, A6/A7 against gaw.ru.
const IPC_TABLE_6_1: [[f64; 7]; 9] = [
    //  B1    B2    B3    B4    A5    A6    A7
    [0.05, 0.10, 0.10, 0.05, 0.13, 0.13, 0.13], // 0–15 V
    [0.05, 0.10, 0.10, 0.05, 0.13, 0.25, 0.13], // 16–30 V
    [0.10, 0.60, 0.60, 0.13, 0.13, 0.40, 0.13], // 31–50 V
    [0.10, 0.60, 1.50, 0.13, 0.13, 0.50, 0.13], // 51–100 V
    [0.20, 0.60, 3.20, 0.40, 0.40, 0.80, 0.40], // 101–150 V
    [0.20, 1.25, 3.20, 0.40, 0.40, 0.80, 0.40], // 151–170 V
    [0.20, 1.25, 6.40, 0.40, 0.40, 0.80, 0.40], // 171–250 V
    [0.20, 1.25, 12.5, 0.40, 0.40, 0.80, 0.80], // 251–300 V
    [0.25, 2.50, 12.5, 0.80, 0.80, 1.50, 0.80], // 301–500 V
];

/// IPC-2221B Table 6-1 additional spacing per volt above 500 V, mm/V, per column.
const IPC_ABOVE_500_MM_PER_V: [f64; 7] = [0.0025, 0.005, 0.025, 0.00305, 0.00305, 0.00305, 0.00305];

impl Ipc2221B {
    /// Minimum conductor spacing from IPC-2221B Table 6-1 for `column` at peak voltage `voltage`
    /// (absolute value used). Above 500 V the table's per-volt increment applies:
    /// `spacing(500 V) + (|V| − 500) · k`. Non-finite voltages return zero.
    #[must_use]
    pub fn min_spacing(column: Ipc2221Column, voltage: ElectricPotential) -> Length {
        let v = voltage.in_unit::<Volt>().abs();
        if !v.is_finite() {
            return Length::default();
        }
        let c = column.index();
        for (row, top) in IPC_ROW_TOPS.iter().enumerate() {
            if v <= *top {
                return mm(IPC_TABLE_6_1[row][c]);
            }
        }
        mm(IPC_TABLE_6_1[8][c] + (v - 500.0) * IPC_ABOVE_500_MM_PER_V[c])
    }
}

/// Minimum spacing from IPC-2221B Table 6-1, runtime column selection.
#[must_use]
pub fn ipc2221b_min_spacing(column: Ipc2221Column, voltage: ElectricPotential) -> Length {
    Ipc2221B::min_spacing(column, voltage)
}

// ---------------------------------------------------------------------------------------------
// IEC 60664-1
// ---------------------------------------------------------------------------------------------

/// Zero-sized marker for the IEC 60664-1 rule set.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Iec60664;

/// Pollution degree of the micro-environment (IEC 60664-1 §4.6.2).
pub trait PollutionDegree: Copy + 'static {
    /// Degree number (1, 2 or 3).
    const DEGREE: u8;
}
/// Pollution degree 1: no pollution or only dry, non-conductive pollution.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Pd1;
/// Pollution degree 2: non-conductive pollution, occasionally temporarily conductive by condensation.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Pd2;
/// Pollution degree 3: conductive pollution, or dry pollution made conductive by condensation.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Pd3;
impl PollutionDegree for Pd1 {
    const DEGREE: u8 = 1;
}
impl PollutionDegree for Pd2 {
    const DEGREE: u8 = 2;
}
impl PollutionDegree for Pd3 {
    const DEGREE: u8 = 3;
}

/// Runtime pollution degree.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum PollutionDegreeKind {
    /// Pollution degree 1.
    Pd1,
    /// Pollution degree 2.
    Pd2,
    /// Pollution degree 3.
    Pd3,
}

impl PollutionDegreeKind {
    const fn index(self) -> usize {
        match self {
            Self::Pd1 => 0,
            Self::Pd2 => 1,
            Self::Pd3 => 2,
        }
    }
}

/// Insulating-material group by comparative tracking index (IEC 60664-1 §4.8.1, CTI per IEC 60112).
pub trait MaterialGroup: Copy + 'static {
    /// Group index: 0 = I, 1 = II, 2 = IIIa, 3 = IIIb.
    const INDEX: usize;
}
/// Material group I: CTI ≥ 600.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct GroupI;
/// Material group II: 400 ≤ CTI < 600.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct GroupIi;
/// Material group IIIa: 175 ≤ CTI < 400.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct GroupIiia;
/// Material group IIIb: 100 ≤ CTI < 175.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct GroupIiib;
impl MaterialGroup for GroupI {
    const INDEX: usize = 0;
}
impl MaterialGroup for GroupIi {
    const INDEX: usize = 1;
}
impl MaterialGroup for GroupIiia {
    const INDEX: usize = 2;
}
impl MaterialGroup for GroupIiib {
    const INDEX: usize = 3;
}

/// Runtime material group.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum MaterialGroupKind {
    /// CTI ≥ 600.
    I,
    /// 400 ≤ CTI < 600.
    II,
    /// 175 ≤ CTI < 400.
    IIIa,
    /// 100 ≤ CTI < 175.
    IIIb,
}

impl MaterialGroupKind {
    /// Material group from a CTI value (IEC 60664-1 §4.8.1). `None` below CTI 100.
    #[must_use]
    pub fn from_cti(cti: Dimensionless) -> Option<Self> {
        let c = cti.into_base();
        if !c.is_finite() || c < 100.0 {
            None
        } else if c >= 600.0 {
            Some(Self::I)
        } else if c >= 400.0 {
            Some(Self::II)
        } else if c >= 175.0 {
            Some(Self::IIIa)
        } else {
            Some(Self::IIIb)
        }
    }

    const fn index(self) -> usize {
        match self {
            Self::I => 0,
            Self::II => 1,
            Self::IIIa => 2,
            Self::IIIb => 3,
        }
    }
}

/// Insulation grade. Reinforced insulation is dimensioned for the next higher preferred impulse
/// voltage for clearance (IEC 60664-1 §5.1.6) and uses twice the creepage distance (§5.2.4).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum InsulationGrade {
    /// Functional, basic or supplementary insulation.
    Basic,
    /// Reinforced insulation.
    Reinforced,
}

/// Where the creepage path lies: printed-wiring material has its own Table F.4 columns.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum CreepageSurface {
    /// Printed wiring material (solder resist does not count as insulation).
    PrintedWiring,
    /// Other insulating material (components, terminal blocks, mouldings).
    OtherMaterial,
}

/// Electric-field condition for clearance dimensioning (IEC 60664-1 Table F.2).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum FieldCondition {
    /// Case A, inhomogeneous field.
    Inhomogeneous,
    /// Case B, homogeneous field (only with verified electrode geometry).
    Homogeneous,
}

/// IEC 60664-1:2007 Table F.2 impulse withstand voltage rows, kV peak.
const F2_IMPULSE_KV: [f64; 23] = [
    0.33, 0.40, 0.50, 0.60, 0.80, 1.0, 1.2, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0, 10., 12., 15.,
    20., 25., 30., 40., 50.,
];
/// Table F.2 Case A (inhomogeneous field), pollution degrees 1, 2, 3 — mm.
const F2_CASE_A: [[f64; 3]; 23] = [
    [0.01, 0.20, 0.80],
    [0.02, 0.20, 0.80],
    [0.04, 0.20, 0.80],
    [0.06, 0.20, 0.80],
    [0.10, 0.20, 0.80],
    [0.15, 0.20, 0.80],
    [0.25, 0.25, 0.80],
    [0.50, 0.50, 0.80],
    [1.0, 1.0, 1.0],
    [1.5, 1.5, 1.5],
    [2.0, 2.0, 2.0],
    [3.0, 3.0, 3.0],
    [4.0, 4.0, 4.0],
    [5.5, 5.5, 5.5],
    [8.0, 8.0, 8.0],
    [11., 11., 11.],
    [14., 14., 14.],
    [18., 18., 18.],
    [25., 25., 25.],
    [33., 33., 33.],
    [40., 40., 40.],
    [60., 60., 60.],
    [75., 75., 75.],
];
/// Table F.2 Case B (homogeneous field), pollution degrees 1, 2, 3 — mm.
const F2_CASE_B: [[f64; 3]; 23] = [
    [0.01, 0.20, 0.80],
    [0.01, 0.20, 0.80],
    [0.01, 0.20, 0.80],
    [0.02, 0.20, 0.80],
    [0.04, 0.20, 0.80],
    [0.06, 0.20, 0.80],
    [0.10, 0.20, 0.80],
    [0.15, 0.20, 0.80],
    [0.30, 0.30, 0.80],
    [0.45, 0.45, 0.80],
    [0.60, 0.60, 0.80],
    [1.2, 1.2, 1.2],
    [1.5, 1.5, 1.5],
    [2.0, 2.0, 2.0],
    [3.0, 3.0, 3.0],
    [3.5, 3.5, 3.5],
    [4.5, 4.5, 4.5],
    [5.5, 5.5, 5.5],
    [8.0, 8.0, 8.0],
    [10., 10., 10.],
    [12.5, 12.5, 12.5],
    [17., 17., 17.],
    [22., 22., 22.],
];
/// Preferred impulse voltages (IEC 60664-1 §4.2.3, footnote 2 of Table F.2), kV.
const PREFERRED_IMPULSE_KV: [f64; 11] = [0.33, 0.5, 0.8, 1.5, 2.5, 4.0, 6.0, 8.0, 12.0, 25.0, 50.0];

/// IEC 60664-1 Table A.2 altitude correction factors for clearances.
const A2_ALTITUDE_M: [f64; 11] = [
    2000., 3000., 4000., 5000., 6000., 7000., 8000., 9000., 10000., 15000., 20000.,
];
const A2_FACTOR: [f64; 11] = [
    1.00, 1.14, 1.29, 1.48, 1.70, 1.95, 2.25, 2.62, 3.02, 6.67, 14.5,
];

/// IEC 60664-1 Table F.4 voltage rows (r.m.s.), V.
const F4_VOLTS: [f64; 31] = [
    10., 12.5, 16., 20., 25., 32., 40., 50., 63., 80., 100., 125., 160., 200., 250., 320., 400.,
    500., 630., 800., 1000., 1250., 1600., 2000., 2500., 3200., 4000., 5000., 6300., 8000., 10000.,
];
const NAN: f64 = f64::NAN;
/// Table F.4 printed-wiring columns [PD1 all groups, PD2 all groups except IIIb] — mm.
const F4_PWM: [[f64; 2]; 31] = [
    [0.025, 0.040],
    [0.025, 0.040],
    [0.025, 0.040],
    [0.025, 0.040],
    [0.025, 0.040],
    [0.025, 0.040],
    [0.025, 0.040],
    [0.025, 0.040],
    [0.040, 0.063],
    [0.063, 0.100],
    [0.100, 0.160],
    [0.160, 0.250],
    [0.250, 0.400],
    [0.400, 0.630],
    [0.560, 1.000],
    [0.75, 1.60],
    [1.0, 2.0],
    [1.3, 2.5],
    [1.8, 3.2],
    [2.4, 4.0],
    [3.2, 5.0],
    [4.2, 6.3],
    [5.6, 8.0],
    [7.5, 10.0],
    [10.0, 12.5],
    [12.5, 16.0],
    [NAN, NAN],
    [NAN, NAN],
    [NAN, NAN],
    [NAN, NAN],
    [NAN, NAN],
];
/// Table F.4 columns [PD1 all groups, PD2 group I, PD2 group II, PD2 group III] — mm.
const F4_PD1_PD2: [[f64; 4]; 31] = [
    [0.080, 0.40, 0.40, 0.40],
    [0.090, 0.42, 0.42, 0.42],
    [0.100, 0.45, 0.45, 0.45],
    [0.110, 0.48, 0.48, 0.48],
    [0.125, 0.50, 0.50, 0.50],
    [0.14, 0.53, 0.53, 0.53],
    [0.16, 0.56, 0.80, 1.10],
    [0.18, 0.60, 0.85, 1.20],
    [0.20, 0.63, 0.90, 1.25],
    [0.22, 0.67, 0.95, 1.30],
    [0.25, 0.71, 1.00, 1.40],
    [0.28, 0.75, 1.05, 1.50],
    [0.32, 0.80, 1.10, 1.60],
    [0.42, 1.00, 1.40, 2.00],
    [0.56, 1.25, 1.80, 2.50],
    [0.75, 1.60, 2.20, 3.20],
    [1.0, 2.0, 2.8, 4.0],
    [1.3, 2.5, 3.6, 5.0],
    [1.8, 3.2, 4.5, 6.3],
    [2.4, 4.0, 5.6, 8.0],
    [3.2, 5.0, 7.1, 10.0],
    [4.2, 6.3, 9.0, 12.5],
    [5.6, 8.0, 11.0, 16.0],
    [7.5, 10.0, 14.0, 20.0],
    [10.0, 12.5, 18.0, 25.0],
    [12.5, 16.0, 22.0, 32.0],
    [16.0, 20.0, 28.0, 40.0],
    [20.0, 25.0, 36.0, 50.0],
    [25.0, 32.0, 45.0, 63.0],
    [32.0, 40.0, 56.0, 80.0],
    [40.0, 50.0, 71.0, 100.0],
];
/// Table F.4 pollution degree 3 columns [group I, group II, group III] — mm.
const F4_PD3: [[f64; 3]; 31] = [
    [1.00, 1.00, 1.00],
    [1.05, 1.05, 1.05],
    [1.10, 1.10, 1.10],
    [1.20, 1.20, 1.20],
    [1.25, 1.25, 1.25],
    [1.30, 1.30, 1.30],
    [1.40, 1.60, 1.80],
    [1.50, 1.70, 1.90],
    [1.60, 1.80, 2.00],
    [1.70, 1.90, 2.10],
    [1.80, 2.00, 2.20],
    [1.90, 2.10, 2.40],
    [2.00, 2.20, 2.50],
    [2.50, 2.80, 3.20],
    [3.20, 3.60, 4.00],
    [4.00, 4.50, 5.00],
    [5.0, 5.6, 6.3],
    [6.3, 7.1, 8.0],
    [8.0, 9.0, 10.0],
    [10.0, 11.0, 12.5],
    [12.5, 14.0, 16.0],
    [16.0, 18.0, 20.0],
    [20.0, 22.0, 25.0],
    [25.0, 28.0, 32.0],
    [32.0, 36.0, 40.0],
    [40.0, 45.0, 50.0],
    [50.0, 56.0, 63.0],
    [63.0, 71.0, 80.0],
    [80.0, 90.0, 100.0],
    [100.0, 110.0, 125.0],
    [125.0, 140.0, 160.0],
];

/// Smallest row whose key is ≥ `x`, or `None` above the table.
fn row_at_least(keys: &[f64], x: f64) -> Option<usize> {
    keys.iter().position(|k| x <= *k + 1e-12)
}

/// Linear interpolation of `value` over `keys` at `x`, using the first row below the table and
/// `None` above it. `NAN` entries count as missing.
fn interpolate(keys: &[f64], x: f64, value: impl Fn(usize) -> f64) -> Option<f64> {
    if !x.is_finite() || x < 0.0 {
        return None;
    }
    if x <= keys[0] {
        let v = value(0);
        return v.is_finite().then_some(v);
    }
    let hi = row_at_least(keys, x)?;
    let lo = hi - 1;
    let (a, b) = (value(lo), value(hi));
    if !(a.is_finite() && b.is_finite()) {
        return None;
    }
    let t = (x - keys[lo]) / (keys[hi] - keys[lo]);
    Some(a + t * (b - a))
}

impl Iec60664 {
    /// Minimum clearance in air up to 2 000 m from IEC 60664-1 Table F.2 for the required impulse
    /// withstand voltage. The next higher tabulated impulse voltage is used. `None` above 50 kV or
    /// for invalid input.
    ///
    /// Reinforced insulation is dimensioned for the next preferred impulse voltage above the
    /// basic requirement (IEC 60664-1 §5.1.6).
    #[must_use]
    pub fn clearance(
        impulse: ElectricPotential,
        pollution: PollutionDegreeKind,
        field: FieldCondition,
        grade: InsulationGrade,
    ) -> Option<Length> {
        let mut kv = impulse.in_unit::<Volt>().abs() / 1000.0;
        if !kv.is_finite() {
            return None;
        }
        if grade == InsulationGrade::Reinforced {
            kv = PREFERRED_IMPULSE_KV
                .iter()
                .copied()
                .find(|p| *p > kv + 1e-12)
                .unwrap_or(kv * 1.6);
        }
        let row = row_at_least(&F2_IMPULSE_KV, kv)?;
        let table = match field {
            FieldCondition::Inhomogeneous => &F2_CASE_A,
            FieldCondition::Homogeneous => &F2_CASE_B,
        };
        Some(mm(table[row][pollution.index()]))
    }

    /// [`Self::clearance`] on printed wiring material, applying the 0.04 mm floor of Table F.2
    /// footnote 3 ("shall not be less than 0,04 mm, as specified in Table F.4").
    #[must_use]
    pub fn clearance_printed_wiring(
        impulse: ElectricPotential,
        pollution: PollutionDegreeKind,
        field: FieldCondition,
        grade: InsulationGrade,
    ) -> Option<Length> {
        let c = Self::clearance(impulse, pollution, field, grade)?;
        Some(c.max(mm(0.04)))
    }

    /// Altitude correction multiplier for clearances, IEC 60664-1 Table A.2: 1.00 up to 2 000 m,
    /// linearly interpolated between tabulated altitudes, `None` above 20 000 m.
    #[must_use]
    pub fn altitude_factor(altitude: Length) -> Option<f64> {
        let h = altitude.into_base();
        if !h.is_finite() || h < 0.0 {
            return None;
        }
        if h <= 2000.0 {
            return Some(1.0);
        }
        interpolate(&A2_ALTITUDE_M, h, |i| A2_FACTOR[i])
    }

    /// Minimum creepage distance from IEC 60664-1 Table F.4 for a working voltage (r.m.s.).
    /// Linear interpolation between rows is applied. Reinforced insulation doubles the value.
    /// `None` outside the tabulated range or where the table gives no value (printed wiring above
    /// 3 200 V).
    ///
    /// Printed wiring at pollution degree 2 uses the "all material groups except IIIb" column;
    /// IIIb uses the pollution-degree-2 group III column.
    #[must_use]
    pub fn creepage(
        working: ElectricPotential,
        pollution: PollutionDegreeKind,
        group: MaterialGroupKind,
        surface: CreepageSurface,
        grade: InsulationGrade,
    ) -> Option<Length> {
        let v = working.in_unit::<Volt>().abs();
        let base = match (surface, pollution) {
            (CreepageSurface::PrintedWiring, PollutionDegreeKind::Pd1) => {
                interpolate(&F4_VOLTS, v, |i| F4_PWM[i][0])
            }
            (CreepageSurface::PrintedWiring, PollutionDegreeKind::Pd2) => {
                if group == MaterialGroupKind::IIIb {
                    interpolate(&F4_VOLTS, v, |i| F4_PD1_PD2[i][3])
                } else {
                    interpolate(&F4_VOLTS, v, |i| F4_PWM[i][1])
                }
            }
            (_, PollutionDegreeKind::Pd3) => {
                let g = group.index().min(2);
                interpolate(&F4_VOLTS, v, |i| F4_PD3[i][g])
            }
            (CreepageSurface::OtherMaterial, PollutionDegreeKind::Pd1) => {
                interpolate(&F4_VOLTS, v, |i| F4_PD1_PD2[i][0])
            }
            (CreepageSurface::OtherMaterial, PollutionDegreeKind::Pd2) => {
                let g = group.index().min(2);
                interpolate(&F4_VOLTS, v, |i| F4_PD1_PD2[i][1 + g])
            }
        }?;
        let factor = if grade == InsulationGrade::Reinforced {
            2.0
        } else {
            1.0
        };
        Some(mm(base * factor))
    }

    /// Minimum groove width `X` considered in creepage measurement (IEC 60664-1 §6.2): 0.25 mm
    /// (PD1), 1.0 mm (PD2), 1.5 mm (PD3); if the associated clearance is below 3 mm, `X` may be
    /// reduced to one third of that clearance.
    #[must_use]
    pub fn groove_width_x(pollution: PollutionDegreeKind, clearance: Length) -> Length {
        let x = mm(match pollution {
            PollutionDegreeKind::Pd1 => 0.25,
            PollutionDegreeKind::Pd2 => 1.0,
            PollutionDegreeKind::Pd3 => 1.5,
        });
        if clearance < mm(3.0) {
            x.min(Length::from_base(clearance.into_base() / 3.0))
        } else {
            x
        }
    }
}

/// Compile-time IEC 60664-1 creepage rule for a fixed pollution degree and material group.
/// The markers are zero-sized, so the column selection folds away at monomorphization.
#[derive(Clone, Copy, Debug, Default)]
pub struct Iec60664Creepage<P: PollutionDegree, M: MaterialGroup> {
    _markers: PhantomData<(P, M)>,
}

impl<P: PollutionDegree, M: MaterialGroup> Iec60664Creepage<P, M> {
    /// New rule handle.
    #[must_use]
    pub const fn new() -> Self {
        Self {
            _markers: PhantomData,
        }
    }

    /// Creepage distance on `surface` for `working` voltage and insulation `grade`.
    #[must_use]
    pub fn creepage(
        &self,
        working: ElectricPotential,
        surface: CreepageSurface,
        grade: InsulationGrade,
    ) -> Option<Length> {
        let pd = match P::DEGREE {
            1 => PollutionDegreeKind::Pd1,
            2 => PollutionDegreeKind::Pd2,
            _ => PollutionDegreeKind::Pd3,
        };
        let mg = match M::INDEX {
            0 => MaterialGroupKind::I,
            1 => MaterialGroupKind::II,
            2 => MaterialGroupKind::IIIa,
            _ => MaterialGroupKind::IIIb,
        };
        Iec60664::creepage(working, pd, mg, surface, grade)
    }
}

// ---------------------------------------------------------------------------------------------
// IEC 60601-1
// ---------------------------------------------------------------------------------------------

/// Zero-sized marker for the IEC 60601-1 rule set.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Iec60601;

/// Means of protection in IEC 60601-1.
pub trait MeansOfProtection: Copy + 'static {
    /// Number of means (1 or 2).
    const COUNT: u8;
    /// `true` for patient protection (MOPP), `false` for operator protection (MOOP).
    const PATIENT: bool;
}
/// One means of operator protection.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct OneMoop;
/// Two means of operator protection.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct TwoMoop;
/// One means of patient protection.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct OneMopp;
/// Two means of patient protection.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct TwoMopp;
impl MeansOfProtection for OneMoop {
    const COUNT: u8 = 1;
    const PATIENT: bool = false;
}
impl MeansOfProtection for TwoMoop {
    const COUNT: u8 = 2;
    const PATIENT: bool = false;
}
impl MeansOfProtection for OneMopp {
    const COUNT: u8 = 1;
    const PATIENT: bool = true;
}
impl MeansOfProtection for TwoMopp {
    const COUNT: u8 = 2;
    const PATIENT: bool = true;
}

/// Runtime means of protection.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum ProtectionKind {
    /// One MOOP.
    OneMoop,
    /// Two MOOP.
    TwoMoop,
    /// One MOPP.
    OneMopp,
    /// Two MOPP.
    TwoMopp,
}

impl ProtectionKind {
    const fn patient(self) -> bool {
        matches!(self, Self::OneMopp | Self::TwoMopp)
    }
    const fn two(self) -> bool {
        matches!(self, Self::TwoMoop | Self::TwoMopp)
    }
}

/// Required spacing for one insulation barrier.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RequiredSpacing {
    /// Minimum creepage distance along surfaces.
    pub creepage: Length,
    /// Minimum air clearance.
    pub clearance: Length,
}

/// IEC 60601-1:2005+AMD2 Table 12 rows, V r.m.s.
const T12_VRMS: [f64; 20] = [
    12., 30., 60., 125., 250., 400., 500., 660., 750., 1000., 1250., 1600., 2000., 2500., 3200.,
    4000., 5000., 6300., 8000., 10000.,
];
/// Table 12 rows, V d.c.
const T12_VDC: [f64; 20] = [
    17., 43., 85., 177., 354., 566., 707., 934., 1061., 1414., 1768., 2263., 2828., 3535., 4525.,
    5656., 7070., 8909., 11312., 14140.,
];
/// Table 12 creepage distance, one MOPP — mm (two MOPP doubles).
const T12_CREEPAGE_1: [f64; 20] = [
    1.7, 2.0, 2.3, 3.0, 4.0, 6.0, 8.0, 10.5, 12.0, 16.0, 20.0, 25.0, 32.0, 40.0, 50.0, 63.0, 80.0,
    100.0, 125.0, 160.0,
];
/// Table 12 air clearance, one MOPP — mm (two MOPP doubles).
const T12_CLEARANCE_1: [f64; 20] = [
    0.8, 1.0, 1.2, 1.6, 2.5, 3.5, 4.5, 6.0, 6.5, 9.0, 11.4, 14.3, 18.3, 22.9, 28.6, 36.0, 45.7,
    57.1, 71.4, 91.4,
];

/// IEC 60601-1 Table 16 working-voltage rows (r.m.s. or d.c.), V.
const T16_V: [f64; 12] = [
    25., 50., 100., 125., 150., 200., 250., 300., 400., 600., 800., 1000.,
];
/// Table 16 creepage for one MOOP: [PD2-I, PD2-II, PD2-III, PD3-I, PD3-II, PD3-III] — mm.
/// Pollution degree 1 uses the air clearance from the appropriate table.
const T16: [[f64; 6]; 12] = [
    [0.5, 0.5, 0.5, 1.3, 1.3, 1.3],
    [0.6, 0.9, 1.2, 1.5, 1.7, 1.9],
    [0.7, 1.0, 1.4, 1.8, 2.0, 2.2],
    [0.8, 1.1, 1.5, 1.9, 2.1, 2.4],
    [0.8, 1.1, 1.6, 2.0, 2.2, 2.5],
    [1.0, 1.4, 2.0, 2.5, 2.8, 3.2],
    [1.3, 1.8, 2.5, 3.2, 3.6, 4.0],
    [1.6, 2.2, 3.2, 4.0, 4.5, 5.0],
    [2.0, 2.8, 4.0, 5.0, 5.6, 6.3],
    [3.2, 4.5, 6.3, 8.0, 9.6, 10.0],
    [4.0, 5.6, 8.0, 10.0, 11.0, 12.5],
    [5.0, 7.1, 10.0, 12.5, 14.0, 16.0],
];

/// Transient overvoltage class of a secondary circuit (IEC 60601-1 Table 15 columns).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum SecondaryTransient {
    /// Transient ≤ 800 V (nominal mains ≤ 150 V).
    UpTo800V,
    /// Transient ≤ 1 500 V (150 V < nominal mains ≤ 300 V).
    UpTo1500V,
    /// Transient ≤ 2 500 V (300 V < nominal mains ≤ 600 V).
    UpTo2500V,
    /// Circuit not subject to transient overvoltages.
    None,
}

/// IEC 60601-1 Table 15 working-voltage rows, V peak or d.c.
const T15_VPEAK: [f64; 8] = [71., 140., 210., 280., 420., 700., 840., 1400.];
/// Table 15 air clearance for one MOOP — mm. Columns:
/// [≤800 V PD1/2, ≤800 V PD3, ≤1500 V PD1/2, ≤1500 V PD3, ≤2500 V, no transient PD1/2].
const T15_ONE: [[f64; 6]; 8] = [
    [0.7, 1.3, 1.0, 1.3, 2.0, 0.4],
    [0.7, 1.3, 1.0, 1.3, 2.0, 0.7],
    [0.9, 1.3, 1.0, 1.3, 2.0, 0.7],
    [1.4, 1.4, 1.4, 1.4, 2.0, 1.1],
    [1.9, 1.9, 1.9, 1.9, 2.0, 1.4],
    [2.5, 2.5, 2.5, 2.5, 2.5, 2.5],
    [3.2, 3.2, 3.2, 3.2, 3.2, 3.2],
    [4.2, 4.2, 4.2, 4.2, 4.2, 4.2],
];
/// Table 15 air clearance for two MOOP — mm, same columns.
const T15_TWO: [[f64; 6]; 8] = [
    [1.4, 2.6, 2.0, 2.6, 4.0, 0.8],
    [1.4, 2.6, 2.0, 2.6, 4.0, 1.4],
    [1.8, 2.6, 2.0, 2.6, 4.0, 1.4],
    [2.8, 2.8, 2.8, 2.8, 4.0, 2.2],
    [3.8, 3.8, 3.8, 3.8, 4.0, 2.8],
    [5.0, 5.0, 5.0, 5.0, 5.0, 5.0],
    [5.0, 5.0, 5.0, 5.0, 5.0, 5.0],
    [5.0, 5.0, 5.0, 5.0, 5.0, 5.0],
];

impl Iec60601 {
    /// MOPP creepage and clearance from IEC 60601-1 Table 12. The row is the lowest one whose
    /// r.m.s. limit covers `working_rms` and whose d.c. limit covers `working_dc`. Table 12 values
    /// apply regardless of pollution degree, overvoltage category and material group (note 1).
    /// `None` above 10 000 V r.m.s. / 14 140 V d.c.
    #[must_use]
    pub fn mopp_spacing(
        working_rms: ElectricPotential,
        working_dc: ElectricPotential,
        two: bool,
    ) -> Option<RequiredSpacing> {
        let rms = working_rms.in_unit::<Volt>().abs();
        let dc = working_dc.in_unit::<Volt>().abs();
        if !(rms.is_finite() && dc.is_finite()) {
            return None;
        }
        let r1 = row_at_least(&T12_VRMS, rms)?;
        let r2 = row_at_least(&T12_VDC, dc)?;
        let row = r1.max(r2);
        let k = if two { 2.0 } else { 1.0 };
        Some(RequiredSpacing {
            creepage: mm(T12_CREEPAGE_1[row] * k),
            clearance: mm(T12_CLEARANCE_1[row] * k),
        })
    }

    /// MOOP creepage from IEC 60601-1 Table 16 for a working voltage (r.m.s. or d.c.). At
    /// pollution degree 1 the table defers to the air clearance, so this returns `None`.
    /// Two MOOP doubles the value (note 1). `None` above 1 000 V.
    #[must_use]
    pub fn moop_creepage(
        working: ElectricPotential,
        pollution: PollutionDegreeKind,
        group: MaterialGroupKind,
        two: bool,
    ) -> Option<Length> {
        if pollution == PollutionDegreeKind::Pd1 {
            return None;
        }
        let v = working.in_unit::<Volt>().abs();
        if !v.is_finite() {
            return None;
        }
        let row = row_at_least(&T16_V, v)?;
        let pd = if pollution == PollutionDegreeKind::Pd2 {
            0
        } else {
            3
        };
        let g = group.index().min(2);
        let k = if two { 2.0 } else { 1.0 };
        Some(mm(T16[row][pd + g] * k))
    }

    /// MOOP air clearance in secondary circuits from IEC 60601-1 Table 15 for a working voltage
    /// (peak or d.c.). `None` above 1 400 V peak, and for circuits without transients at
    /// pollution degree 3 (no tabulated value).
    #[must_use]
    pub fn moop_secondary_clearance(
        working_peak: ElectricPotential,
        pollution: PollutionDegreeKind,
        transient: SecondaryTransient,
        two: bool,
    ) -> Option<Length> {
        let v = working_peak.in_unit::<Volt>().abs();
        if !v.is_finite() {
            return None;
        }
        let row = row_at_least(&T15_VPEAK, v)?;
        let pd3 = pollution == PollutionDegreeKind::Pd3;
        let col = match transient {
            SecondaryTransient::UpTo800V => usize::from(pd3),
            SecondaryTransient::UpTo1500V => 2 + usize::from(pd3),
            SecondaryTransient::UpTo2500V => 4,
            SecondaryTransient::None => {
                if pd3 {
                    return None;
                }
                5
            }
        };
        let table = if two { &T15_TWO } else { &T15_ONE };
        Some(mm(table[row][col]))
    }

    /// Spacing for any means of protection. MOPP uses Table 12. MOOP uses the Table 15 secondary
    /// clearance and Table 16 creepage; at pollution degree 1 the creepage equals the clearance.
    /// Creepage is never below clearance (Table 16 note 2). For MOOP, `working_peak` is the peak
    /// working voltage and `working_rms` the r.m.s./d.c. working voltage.
    #[must_use]
    pub fn spacing(
        protection: ProtectionKind,
        working_rms: ElectricPotential,
        working_peak: ElectricPotential,
        pollution: PollutionDegreeKind,
        group: MaterialGroupKind,
        transient: SecondaryTransient,
    ) -> Option<RequiredSpacing> {
        if protection.patient() {
            return Self::mopp_spacing(working_rms, working_peak, protection.two());
        }
        let clearance =
            Self::moop_secondary_clearance(working_peak, pollution, transient, protection.two())?;
        let creepage = Self::moop_creepage(working_rms, pollution, group, protection.two())
            .unwrap_or(clearance)
            .max(clearance);
        Some(RequiredSpacing {
            creepage,
            clearance,
        })
    }
}

/// Compile-time IEC 60601-1 spacing rule for a fixed means of protection.
#[derive(Clone, Copy, Debug, Default)]
pub struct MedicalSpacing<M: MeansOfProtection> {
    _marker: PhantomData<M>,
}

impl<M: MeansOfProtection> MedicalSpacing<M> {
    /// New rule handle.
    #[must_use]
    pub const fn new() -> Self {
        Self {
            _marker: PhantomData,
        }
    }

    /// Required spacing (see [`Iec60601::spacing`]).
    #[must_use]
    pub fn spacing(
        &self,
        working_rms: ElectricPotential,
        working_peak: ElectricPotential,
        pollution: PollutionDegreeKind,
        group: MaterialGroupKind,
        transient: SecondaryTransient,
    ) -> Option<RequiredSpacing> {
        let kind = match (M::PATIENT, M::COUNT) {
            (false, 1) => ProtectionKind::OneMoop,
            (false, _) => ProtectionKind::TwoMoop,
            (true, 1) => ProtectionKind::OneMopp,
            (true, _) => ProtectionKind::TwoMopp,
        };
        Iec60601::spacing(kind, working_rms, working_peak, pollution, group, transient)
    }
}

// ---------------------------------------------------------------------------------------------
// Air clearance vs surface creepage around slots
// ---------------------------------------------------------------------------------------------

/// A routed slot, groove or cut-out through the board, as a closed polygon of integer-nanometre
/// vertices.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Slot {
    /// Closed outline vertices.
    pub outline: Vec<Point>,
}

fn slot_edges(slot: &Slot) -> impl Iterator<Item = (Point, Point)> + '_ {
    let n = slot.outline.len();
    (0..n).map(move |i| (slot.outline[i], slot.outline[(i + 1) % n]))
}

/// Whether the segment `a`–`b` passes through the interior of `slot`.
fn crosses_slot(a: Point, b: Point, slot: &Slot) -> bool {
    if slot.outline.len() < 3 || a == b {
        return false;
    }
    for (c, d) in slot_edges(slot) {
        if segments_cross(a, b, c, d) {
            return true;
        }
    }
    // Proper crossings are caught above; a segment lying inside the slot (or entering it along an
    // edge) is caught by its midpoint.
    let mid = Point::new(
        Nm(a.x.0 / 2 + b.x.0 / 2 + (a.x.0 % 2 + b.x.0 % 2) / 2),
        Nm(a.y.0 / 2 + b.y.0 / 2 + (a.y.0 % 2 + b.y.0 % 2) / 2),
    );
    point_in_polygon(mid, &slot.outline)
}

/// Straight-line air clearance between two points: the Euclidean distance (IEC 60664-1 §3.3,
/// clearance is the shortest distance through air).
#[must_use]
pub fn air_clearance(a: Point, b: Point) -> Length {
    a.euclid(b)
}

/// Shortest surface creepage path between `a` and `b` along the laminate, going around every slot
/// at least `groove_x` wide (IEC 60664-1 §6.2: grooves narrower than `X` are bridged straight
/// across). Computed on the visibility graph of the slot vertices plus `a` and `b` with Dijkstra's
/// algorithm. Returns the Euclidean distance when no slot interrupts the straight path.
///
/// A path that touches a slot corner is allowed (the surface path runs along the slot wall).
#[must_use]
pub fn surface_creepage(a: Point, b: Point, slots: &[Slot], groove_x: Length) -> Length {
    let x_nm = groove_x.into_base() * 1e9;
    let active: Vec<&Slot> = slots
        .iter()
        .filter(|s| s.outline.len() >= 3 && slot_width_nm(s) + 1e-6 >= x_nm)
        .collect();
    let blocked = |p: Point, q: Point| active.iter().any(|s| crosses_slot(p, q, s));
    if !blocked(a, b) {
        return a.euclid(b);
    }
    let mut nodes = vec![a, b];
    for s in &active {
        nodes.extend(s.outline.iter().copied());
    }
    let n = nodes.len();
    let mut dist = vec![f64::INFINITY; n];
    let mut done = vec![false; n];
    dist[0] = 0.0;
    for _ in 0..n {
        let mut u = usize::MAX;
        for i in 0..n {
            if !done[i] && (u == usize::MAX || dist[i] < dist[u]) {
                u = i;
            }
        }
        if u == usize::MAX || !dist[u].is_finite() || u == 1 {
            break;
        }
        done[u] = true;
        for v in 0..n {
            if done[v] || v == u || blocked(nodes[u], nodes[v]) {
                continue;
            }
            let d = dist[u] + nodes[u].euclid(nodes[v]).into_base() * 1e9;
            if d < dist[v] {
                dist[v] = d;
            }
        }
    }
    Length::from_base(dist[1] * 1e-9)
}

/// Width of a slot: the minimum distance between non-adjacent edges (the short side of a
/// rectangular slot). For a triangle, the smallest altitude.
fn slot_width_nm(slot: &Slot) -> f64 {
    let n = slot.outline.len();
    let mut best = f64::INFINITY;
    for i in 0..n {
        for j in (i + 1)..n {
            if j == i + 1 || (i == 0 && j == n - 1) {
                continue;
            }
            let (a, b) = (slot.outline[i], slot.outline[(i + 1) % n]);
            let (c, d) = (slot.outline[j], slot.outline[(j + 1) % n]);
            best = best.min(dist_seg_seg_nm(a, b, c, d));
        }
    }
    if best.is_finite() {
        return best;
    }
    let mut alt = f64::INFINITY;
    for i in 0..n {
        let (a, b) = (slot.outline[i], slot.outline[(i + 1) % n]);
        let p = slot.outline[(i + 2) % n];
        alt = alt.min(dist_seg_seg_nm(p, p, a, b));
    }
    alt
}

#[cfg(test)]
mod tests;
