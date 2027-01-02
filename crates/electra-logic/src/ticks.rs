//! Time in whole femtoseconds.
use aequitas::systems::si::quantities::Time;

pub(crate) type Ticks = u64;

/// Femtoseconds in a second.
const RATE: f64 = 1e15;
/// Longest time, about an hour and a quarter. Sums of two of them still fit.
const LONGEST: f64 = (1_u64 << 62) as f64;

/// Nearest number of ticks. `None` for a negative time, for one that is too long and for one that
/// is not zero but would become it.
pub(crate) fn ticks(time: Time) -> Option<Ticks> {
    let exact = time.into_base() * RATE;
    let whole = exact.round();
    let fits = (0. ..LONGEST).contains(&whole) && (whole > 0. || exact == 0.);
    fits.then_some(whole as Ticks)
}

/// Nearest number of ticks, the largest one for a time that is too long. `None` before zero.
pub(crate) fn nearest(time: Time) -> Option<Ticks> {
    let whole = (time.into_base() * RATE).round();
    (whole >= 0.).then_some(whole as Ticks)
}

/// Instant of a tick.
pub(crate) fn instant(ticks: Ticks) -> crate::Instant {
    crate::Instant::new(time(ticks)).expect("simulation ticks are finite")
}

/// Time of a tick. It leads back to this tick, or after some seconds, where the numbers are
/// further apart than the ticks, to one that is not earlier.
pub(crate) fn time(ticks: Ticks) -> Time {
    let mut seconds = ticks as f64 / RATE;
    while nearest(Time::from_base(seconds)).is_some_and(|back| back < ticks) {
        seconds = seconds.next_up();
    }
    Time::from_base(seconds)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn times_round_to_ticks_and_back() {
        for (seconds, expected) in [
            (0., Some(0)),
            (1e-15, Some(1)),
            (0.1e-6 + 0.2e-6, Some(300_000_000)),
            (0.4e-15, None),
            (-1e-9, None),
            (f64::NAN, None),
            (f64::INFINITY, None),
            (1e4, None),
        ] {
            assert_eq!(ticks(Time::from_base(seconds)), expected, "{seconds}");
        }
        assert_eq!(time(101_000_000), Time::from_base(101e-9));
        let mut at: Ticks = 1;
        while at < 1 << 61 {
            let back = ticks(time(at)).unwrap();
            assert!(back >= at && back - at <= at >> 51, "{at} {back}");
            at += at / 1000 + 333;
        }
    }
}
