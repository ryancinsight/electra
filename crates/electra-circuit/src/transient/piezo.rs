//! Time-domain form of the multimode Butterworth–Van Dyke port.
use super::{LinearMode, ModeError};
use crate::{ElectricPotential, ElectricalImpedance};
use electra_ac::piezo::BvdLoad;

/// Connection of the electrodes between two switching events.
#[derive(Clone, Copy, Debug)]
pub enum PortDrive {
    /// Nothing connected. The element rings into its own clamped capacitance.
    Open,
    /// A constant voltage behind a positive series resistance.
    Source {
        /// Open-circuit source voltage.
        voltage: ElectricPotential,
        /// Source resistance.
        resistance: ElectricalImpedance,
    },
}

/// State equations of a piezoelectric port for one connection.
///
/// `STATES` must equal `2 * MODES + 1`; another value does not compile. The
/// state holds the electrode voltage, then for each mode its motional current
/// and the voltage on its motional capacitance, all in SI base units.
///
/// ```
/// use electra_ac::{Capacitance, Inductance, piezo::BvdLoad};
/// use electra_circuit::{ElectricalImpedance, transient::{LinearMode, PortDrive, Time, piezo_mode}};
/// let element = BvdLoad::new(
///     ElectricalImpedance::from_base(318.),
///     Inductance::from_base(76e-6),
///     Capacitance::from_base(83e-12),
///     Capacitance::from_base(250e-12),
/// ).unwrap();
/// let open: LinearMode<3> = piezo_mode(&element, PortDrive::Open).unwrap();
/// // The electrodes start at 10 V with the element at rest.
/// let later = open.over(Time::from_base(100e-9)).unwrap().apply(&[10., 0., 0.]).unwrap();
/// assert!(later[0] < 10. && later[1] > 0.);
/// ```
pub fn piezo_mode<const MODES: usize, const STATES: usize>(
    load: &BvdLoad<MODES>,
    drive: PortDrive,
) -> Result<LinearMode<STATES>, ModeError> {
    const { assert!(STATES == 2 * MODES + 1, "STATES must be 2 * MODES + 1") };
    let (conductance, voltage) = match drive {
        PortDrive::Open => (0., 0.),
        PortDrive::Source {
            voltage,
            resistance,
        } => {
            let ohms = resistance.into_base();
            if !ohms.is_finite() || ohms <= 0. {
                return Err(ModeError::Input);
            }
            (ohms.recip(), voltage.into_base())
        }
    };
    let mut a = [[0.; STATES]; STATES];
    let mut b = [0.; STATES];
    b[0] = conductance * voltage / load.clamped().into_base();
    equations(load, conductance, &mut a);
    LinearMode::new(a, b)
}

/// Write the coefficients of the element behind a source conductance into the first
/// `2 * MODES + 1` rows and columns of `a`.
pub(super) fn equations<const MODES: usize, const N: usize>(
    load: &BvdLoad<MODES>,
    conductance: f64,
    a: &mut [[f64; N]; N],
) {
    let clamped = load.clamped().into_base();
    a[0][0] = -conductance / clamped;
    for (k, mode) in load.modes().iter().enumerate() {
        let (current, charge) = (2 * k + 1, 2 * k + 2);
        let inductance = mode.inductance.into_base();
        a[0][current] = -1. / clamped;
        a[current][0] = 1. / inductance;
        a[current][current] = -mode.resistance.into_base() / inductance;
        a[current][charge] = -1. / inductance;
        a[charge][current] = 1. / mode.capacitance.into_base();
    }
}
