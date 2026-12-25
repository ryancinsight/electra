//! Preferred numbers of IEC 60063.

/// The rounded values of E24, which do not all follow the formula of the finer series.
const E24: [u32; 24] = [
    100, 110, 120, 130, 150, 160, 180, 200, 220, 240, 270, 300, 330, 360, 390, 430, 470, 510, 560,
    620, 680, 750, 820, 910,
];

/// A series of preferred numbers. Each holds the ones before it, but for E24 and E48.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Series {
    /// 6 values per decade, meant for 20 %.
    E6,
    /// 12 values per decade, meant for 10 %.
    E12,
    /// 24 values per decade, meant for 5 %.
    E24,
    /// 96 values per decade, meant for 1 %.
    E96,
    /// 192 values per decade, meant for 0.5 % and less.
    E192,
}

impl Series {
    /// Values from 100 to 999 in rising order.
    fn values(self) -> impl Iterator<Item = u32> {
        let (count, coarse) = match self {
            Self::E6 => (6, true),
            Self::E12 => (12, true),
            Self::E24 => (24, true),
            Self::E96 => (96, false),
            Self::E192 => (192, false),
        };
        (0..count).map(move |k| {
            if coarse {
                E24[k * (24 / count)]
            } else {
                let exact = 100. * 10_f64.powf(k as f64 / count as f64);
                // The standard has 920 where the formula gives 919.
                match exact.round() as u32 {
                    919 => 920,
                    value => value,
                }
            }
        })
    }

    /// Whether a positive value is one of the series, within what a number can hold.
    #[must_use]
    pub fn contains(self, value: f64) -> bool {
        self.nearest(value)
            .is_some_and(|near| (near / value - 1.).abs() < 1e-6)
    }

    /// Value of the series with the smallest ratio to a positive value.
    #[must_use]
    pub fn nearest(self, value: f64) -> Option<f64> {
        if !(value > 0. && value.is_finite()) {
            return None;
        }
        let decade = value.log10().floor();
        // Powers of ten above 1e22 or below are not exact, but no part has such a value.
        let near = [decade - 1., decade, decade + 1.].into_iter();
        near.flat_map(|power| {
            self.values().map(move |digits| {
                let exponent = power as i32 - 2;
                if exponent < 0 {
                    f64::from(digits) / 10_f64.powi(-exponent)
                } else {
                    f64::from(digits) * 10_f64.powi(exponent)
                }
            })
        })
        .min_by(|a, b| {
            let distance = |x: f64| (x / value).ln().abs();
            distance(*a).total_cmp(&distance(*b))
        })
    }

    /// Coarsest series that holds a value.
    #[must_use]
    pub fn of(value: f64) -> Option<Self> {
        [Self::E6, Self::E12, Self::E24, Self::E96, Self::E192]
            .into_iter()
            .find(|series| series.contains(value))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn values_match_the_standard() {
        let e96: Vec<u32> = Series::E96.values().collect();
        assert_eq!(e96.len(), 96);
        assert_eq!(e96[..6], [100, 102, 105, 107, 110, 113]);
        assert_eq!(e96[92..], [909, 931, 953, 976]);
        let e192: Vec<u32> = Series::E192.values().collect();
        assert!(e192.contains(&920) && !e192.contains(&919));
        assert_eq!(e192[190..], [976, 988]);
        assert_eq!(
            Series::E6.values().collect::<Vec<_>>(),
            [100, 150, 220, 330, 470, 680]
        );
    }

    #[test]
    fn finds_the_coarsest_series() {
        assert_eq!(Series::of(4700.), Some(Series::E6));
        assert_eq!(Series::of(3.9e-9), Some(Series::E12));
        assert_eq!(Series::of(5.1e3), Some(Series::E24));
        assert_eq!(Series::of(49.9), Some(Series::E96));
        assert_eq!(Series::of(920.), Some(Series::E192));
        assert_eq!(Series::of(50.), None);
        assert_eq!(Series::E24.nearest(9.8), Some(10.));
        assert_eq!(Series::E24.nearest(0.), None);
    }
}
