//! SPICE absolute readings are affine. DTEMP is an interval with unit slope.
use crate::semiconductor::ThermodynamicTemperature;
use aequitas::systems::si::quantities::TemperatureDifference;
use aequitas::systems::si::units::DegreeCelsius;

/// The compact models divide by absolute temperature. Reject nonpositive or
/// nonfinite values before building a model, including overflow after DTEMP.
fn positive(value: ThermodynamicTemperature) -> Result<ThermodynamicTemperature, String> {
    let kelvin = value.into_base();
    if kelvin.is_finite() && kelvin > 0. {
        Ok(value)
    } else {
        Err("a temperature must be above -273.15 C".into())
    }
}

pub(super) fn absolute(celsius: f64) -> Result<ThermodynamicTemperature, String> {
    positive(ThermodynamicTemperature::from_affine_unit::<DegreeCelsius>(
        celsius,
    ))
}

pub(super) fn shifted(
    operating: ThermodynamicTemperature,
    rise: f64,
) -> Result<ThermodynamicTemperature, String> {
    positive(operating + TemperatureDifference::from_unit::<DegreeCelsius>(rise))
}
