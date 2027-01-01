//! Exercise deck, model and instance temperatures through the public parser.
use electra_circuit::parse_nonlinear;
use tracing::info_span;

fn trace() -> tracing::subscriber::DefaultGuard {
    tracing::subscriber::set_default(
        tracing_subscriber::fmt()
            .with_test_writer()
            .with_span_events(tracing_subscriber::fmt::format::FmtSpan::FULL)
            .finish(),
    )
}

#[test]
fn absolute_temperature_domain() {
    let _trace = trace();
    let limit = -273.15_f64;
    for c in [limit.next_down(), limit, limit.next_up(), -40., 0., 85.] {
        for prefix in [".temp ", ".options temp="] {
            let input = info_span!("arrange", c, prefix)
                .in_scope(|| format!("* resistor\nV1 a 0 1\nR1 a 0 1k\n{prefix}{c}\n.end"));
            let result = info_span!("act").in_scope(|| parse_nonlinear(&input));
            info_span!("assert").in_scope(|| {
                if c <= limit {
                    assert!(result.is_err());
                } else {
                    let actual = result.unwrap().temperature().into_base();
                    assert_eq!(actual.to_bits(), (c - limit).to_bits());
                }
            });
        }
    }
}

#[test]
fn reject_invalid_device_temperatures_at_the_netlist_boundary() {
    let _trace = trace();
    for (instance, model, deck) in [
        ("temp=-273.15", "", ""),
        ("dtemp=-300.15", "", ""),
        ("dtemp=1e308", "", ".temp 1e308"),
        ("", "tnom=-273.15", ""),
        ("", "tref=-274", ""),
    ] {
        let input = info_span!("arrange", instance, model, deck).in_scope(|| {
            format!(
                "* diode\nV1 a 0 0.1\nD1 a 0 dmod {instance}\n.model dmod d(is=1p {model})\n{deck}\n.end"
            )
        });
        let result = info_span!("act").in_scope(|| parse_nonlinear(&input));
        info_span!("assert").in_scope(|| {
            let error = result
                .err()
                .expect("invalid temperature accepted")
                .to_string();
            assert!(
                error.contains("a temperature must be above -273.15 C"),
                "{error}"
            );
        });
    }
    for invalid in [
        ".temp NaN",
        ".options tnom=inf",
        ".options temp=1e999",
        ".temp 1\n.temp 2",
    ] {
        let input = info_span!("arrange", invalid)
            .in_scope(|| format!("* resistor\nV1 a 0 1\nR1 a 0 1k\n{invalid}\n.end"));
        let result = info_span!("act").in_scope(|| parse_nonlinear(&input));
        info_span!("assert").in_scope(|| assert!(result.is_err()));
    }
}

#[test]
fn diode_at_nominal_temperature() {
    let _trace = trace();
    for (deck, instance, model) in [
        (".temp 85", "", "tnom=85"),
        (".options tnom=85", "temp=85", ""),
        (".temp 25", "dtemp=60", "tref=85"),
    ] {
        let input = info_span!("arrange",deck,instance,model).in_scope(||format!("* diode\nV1 a 0 0.125\nD1 a 0 dmod {instance}\n.model dmod d(is=1u {model})\n{deck}\n.options gmin=1p\n.end"));
        let point = info_span!("act").in_scope(|| {
            let parsed = parse_nonlinear(&input).unwrap();
            parsed.operating_point(parsed.options()).unwrap()
        });
        info_span!("assert").in_scope(|| {
            // At T = Tnom the saturation law is unity. KCL fixes the source sign.
            let exponent: f64 = 0.125 * 1.602176634e-19 / (1.380649e-23 * 358.15);
            let expected = -1e-6 * exponent.exp_m1() - 0.125 * 1e-12;
            let actual = point.amperes[0].1.into_base();
            assert!(
                point.residual_amperes.into_base().abs()
                    <= electra_circuit::nonlinear::NewtonOptions::default()
                        .current_absolute
                        .into_base()
            );
            // Allow the measured KCL residual and first-order rounding of the
            // thermal voltage, exponent and current (exp sensitivity < 5).
            let bound =
                point.residual_amperes.into_base().abs() + 32. * f64::EPSILON * expected.abs();
            assert!(
                (actual - expected).abs() <= bound,
                "{actual} vs {expected}, bound {bound}"
            );
        });
    }
}

#[test]
fn control_validates_overrides_even_without_a_subsequent_solve() {
    let _trace = trace();
    for command in ["temp=-273.15", "temp=25 tnom=-274"] {
        let input = info_span!("arrange", command).in_scope(|| {
            format!("* resistor\nV1 a 0 1\nR1 a 0 1k\n.control\nop\noption {command}\n.endc\n.end")
        });
        let result = info_span!("act").in_scope(|| electra_circuit::run_control(&input));
        info_span!("assert").in_scope(|| {
            let error = result.expect_err("invalid override accepted").to_string();
            assert!(
                error.contains("a temperature must be above -273.15 C"),
                "{error}"
            );
        });
    }
}
