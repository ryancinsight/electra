//! Round-8 bug hunt regression tests for `electra-circuit` (`R8-2`, `R8-3`, `R8-4`, `R8-7`, `R8-15`).

use aequitas::systems::si::quantities::Length;
use electra_ac::touchstone::TouchstoneNP;
use electra_ac::{Complex64, Frequency};
use electra_circuit::nonlinear::{
    CapacitancePerLength, ConductancePerLength, InductancePerLength, LosslessLineSpec,
    LossyLineSpec, NewtonOptions, NonlinearCircuit, ResistancePerLength, TouchstoneDcPolicy,
    TouchstoneNPortSpec, TransmissionLine,
};
use electra_circuit::{ElectricalImpedance, Time, parse, parse_nonlinear_file};
use std::time::{SystemTime, UNIX_EPOCH};

/// R8-2 (#379): an extremely lossy RLGC line whose `r_tot * g_tot` overflows must NOT stamp a
/// 0 V `#dc_short` between port 1 and port 2; it must isolate the ports with the exact semi-infinite
/// shunt conductance `sqrt(G/R)`.
#[test]
fn r8_2_extreme_lossy_tline_dc_isolates_ports_instead_of_shorting() {
    let spec = LossyLineSpec::new(
        ResistancePerLength::from_base(1e100),
        InductancePerLength::from_base(1e-6),
        ConductancePerLength::from_base(1e100),
        CapacitancePerLength::from_base(1e-10),
        Length::from_base(1e60),
    )
    .unwrap();
    let mut c = NonlinearCircuit::new(parse("V1 in 0 10\nRs in p1 1\nRload p2 0 50\n").unwrap());
    c.transmission_line("O1", ["p1", "0", "p2", "0"], TransmissionLine::Lossy(spec))
        .unwrap();

    let op = c.operating_point(NewtonOptions::default()).unwrap();
    let vp1 = op.voltage("p1").unwrap().into_base();
    let vp2 = op.voltage("p2").unwrap().into_base();
    assert!(
        (vp1 - 5.0).abs() < 1e-9,
        "expected V(p1) = 5.0 V across 1 Ohm + 1 S divider, got {vp1}"
    );
    assert!(
        vp2.abs() < 1e-12,
        "expected V(p2) = 0.0 V (DC-isolated), got {vp2}"
    );
}

/// R8-3 (#379): `LosslessLineSpec::new` must reject overflow/underflow of `Z0*TD` or `TD/Z0`
/// before `to_line()` can panic, and `LossyLineSpec::high_freq_impedance` must avoid `(L/C)` overflow.
#[test]
fn r8_3_lossless_and_lossy_spec_extremes() {
    assert!(
        LosslessLineSpec::new(
            ElectricalImpedance::from_base(1e200),
            Time::from_base(1e200),
        )
        .is_err()
    );
    assert!(
        LosslessLineSpec::new(
            ElectricalImpedance::from_base(1e200),
            Time::from_base(1e-200),
        )
        .is_err()
    );
    let lossy = LossyLineSpec::new(
        ResistancePerLength::from_base(0.0),
        InductancePerLength::from_base(1e200),
        ConductancePerLength::from_base(0.0),
        CapacitancePerLength::from_base(1e-200),
        Length::from_base(1.0),
    )
    .unwrap();
    let z_hf = lossy.high_freq_impedance().into_base();
    assert!(
        z_hf.is_finite() && (z_hf - 1e200).abs() / 1e200 < 1e-12,
        "expected finite high_freq_impedance 1e200, got {z_hf}"
    );
}

/// R8-7 (#379): `TouchstoneNPortSpec::s_at(0 Hz)` must NOT silently extrapolate DC when
/// `f_min > 0` even if `f_min <= 1e-12 * f_max`.
#[test]
fn r8_7_touchstone_s_at_rejects_dc_extrapolation_for_small_fmin() {
    let data = TouchstoneNP {
        ports: 1,
        references: vec![ElectricalImpedance::from_base(50.0)],
        points: vec![
            (Frequency::from_base(1e-3), vec![Complex64::new(0.5, 0.0)]),
            (Frequency::from_base(10e9), vec![Complex64::new(0.1, 0.0)]),
        ],
    };
    let spec = TouchstoneNPortSpec::from_touchstone(data)
        .unwrap()
        .with_dc_policy(TouchstoneDcPolicy::RequireDcPoint);
    assert!(
        spec.s_at(Frequency::from_base(0.0)).is_err(),
        "0 Hz must be rejected when f_min = 1e-3 Hz"
    );
    assert!(spec.s_at(Frequency::from_base(1e-3)).is_ok());
    assert!(spec.s_at(Frequency::from_base(10e9)).is_ok());
}

/// R8-15 (#379): Touchstone `S` card must preserve spaces around `=` inside quoted file paths
/// and keep `{expr}` with spaces intact.
#[test]
fn r8_15_touchstone_card_preserves_quoted_equals_and_spaced_braces() {
    let stamp = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    let dir = std::env::temp_dir().join(format!("electra_r8_15_{}_{}", std::process::id(), stamp));
    std::fs::create_dir_all(&dir).unwrap();
    let s2p_name = "path with = equals.s2p";
    let s2p_path = dir.join(s2p_name);
    let s2p_body = "\
# Hz S RI R 50
0.0 0.0 0.0 1.0 0.0 1.0 0.0 0.0 0.0
1e9 0.0 0.0 1.0 0.0 1.0 0.0 0.0 0.0
";
    std::fs::write(&s2p_path, s2p_body).unwrap();

    let deck_path = dir.join("test.cir");
    let deck = format!(
        "\
* R8-15 quoted path with spaces around = and spaced brace expressions
.param half_z = 25
V1 in 0 1
R1 in p1 50
S1 p1 0 p2 0 file = \"{s2p_name}\" z0 = {{ half_z + 25 }} dc = strict order = {{ 1 + 1 }}
R2 p2 0 50
.end
"
    );
    std::fs::write(&deck_path, &deck).unwrap();
    let parsed = parse_nonlinear_file(&deck_path);
    let _ = std::fs::remove_dir_all(&dir);
    let parsed = parsed.expect("S card with quoted '=' path and spaced {expr} must parse");
    let op = parsed.operating_point(NewtonOptions::default()).unwrap();
    let vp2 = op
        .volts
        .iter()
        .find(|(n, _)| n.eq_ignore_ascii_case("p2"))
        .unwrap()
        .1
        .into_base();
    assert!(
        (vp2 - 0.5).abs() < 1e-6,
        "expected thru-line V(p2)=0.5 V, got {vp2}"
    );
}
