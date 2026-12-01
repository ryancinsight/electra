//! Excitation changes must preserve the compensated supernode current balance.
use electra_circuit::parse;

#[test]
fn voltage_sweep_preserves_small_terms_between_opposing_offset_currents() {
    for (terminals, polarity) in [("tap zero", 1.), ("zero tap", -1.)] {
        let deck = |v: f64| {
            format!(
                "Vz zero 0 0\nVhi hi 0 1e16\nVlo lo 0 -1e16\nVscan {terminals} {v}\nRhi x hi 1\nRtap x tap 1\nRlo x lo 1\n.dc Vscan -1 1 1"
            )
        };
        let circuit = parse(&deck(0.)).unwrap();
        let mut sweep = circuit.dc_sweep(Default::default()).unwrap();
        for excitation in [-1., 0., 1.] {
            let sample = sweep.next_point().unwrap().unwrap();
            let reference = parse(&deck(excitation)).unwrap();
            let reference = reference.operating_point(Default::default()).unwrap();
            let expected = polarity * excitation / 3.;
            let node = |result: &electra_circuit::DcResult<'_>| {
                result
                    .volts
                    .iter()
                    .find(|(name, _)| *name == "x")
                    .unwrap()
                    .1
                    .into_base()
            };
            assert_eq!(node(&reference), expected);
            assert_eq!(node(sample.result), expected);
        }
        assert!(sweep.next_point().unwrap().is_none());
    }
}

#[test]
fn restoring_a_prefix_keeps_the_current_bias_correction() {
    let deck = |v: f64| {
        format!(
            "Vz z 0 0\nVscan a z {v}\nVlo lo 0 -1e16\nIbig 0 x 1e16\nIsmall 0 x 1\nRz1 x 0 1\nRz2 0 x 1\nRa x a 1\nRlo x lo 1\n.dc Vscan -1 1 1"
        )
    };
    let circuit = parse(&deck(9.)).unwrap();
    let mut sweep = circuit.dc_sweep(Default::default()).unwrap();
    for v in [-1., 0., 1.] {
        let sample = sweep.next_point().unwrap().unwrap().result;
        let reference = parse(&deck(v)).unwrap();
        let reference = reference.operating_point(Default::default()).unwrap();
        assert_eq!(sample.volts, reference.volts);
        assert_eq!(sample.amperes, reference.amperes);
        assert_eq!(
            sample
                .volts
                .iter()
                .find(|(n, _)| *n == "x")
                .unwrap()
                .1
                .into_base(),
            (1. + v) / 4.
        );
    }
}

#[test]
fn changing_a_parent_reconstructs_descendants_and_stationary_rows() {
    use std::fmt::Write;
    for moving in [0, 1, 4, 8] {
        let deck = |v: f64| {
            let mut text = String::new();
            for i in 0..9 {
                let bias = if i == moving { v } else { 3. };
                writeln!(text, "V{i} a{i} 0 {bias}\nVb{i} b{i} a{i} 2\nVc{i} a{i} c{i} 1\nRd{i} x{i} b{i} 4\nRe{i} c{i} x{i} 2\nI{i} x{i} 0 0.25").unwrap();
            }
            writeln!(text, ".dc V{moving} 4 -4 -2").unwrap();
            text
        };
        let circuit = parse(&deck(123.)).unwrap();
        let mut sweep = circuit.dc_sweep(Default::default()).unwrap();
        for v in [4., 2., 0., -2., -4.] {
            let sample = sweep.next_point().unwrap().unwrap().result;
            let reference = parse(&deck(v)).unwrap();
            let point = reference.operating_point(Default::default()).unwrap();
            assert_eq!(sample.volts, point.volts);
            assert_eq!(sample.amperes, point.amperes);
            assert_eq!(sample.residual_amperes, point.residual_amperes);
            assert_eq!(sample.sweeps, point.sweeps);
        }
    }
}

#[test]
fn internal_source_with_no_varying_reduced_stamp_updates_its_reaction() {
    let circuit =
        parse("Vref a 0 0\nVscan b a 0\nRinternal b a 2\nRx x 0 1\nIext 0 x 1\n.dc Vscan 0 2 1")
            .unwrap();
    let mut sweep = circuit.dc_sweep(Default::default()).unwrap();
    for v in [0., 1., 2.] {
        let p = sweep.next_point().unwrap().unwrap().result;
        assert_eq!(p.amperes[1].1.into_base(), -v / 2.);
        assert_eq!(p.amperes[2].1.into_base(), v / 2.);
        assert_eq!(p.amperes[3].1.into_base(), 1.);
    }
}

#[test]
fn overflowing_a_later_stamp_terminates_the_sweep_at_that_excitation() {
    use electra_circuit::{SolveError, SourceValue, SweepError};
    let circuit =
        parse("Vz z 0 0\nVscan a z 1e308\nRx x 0 1\nRa x a 0.5\n.dc Vscan 0 1e308 1e308").unwrap();
    let mut sweep = circuit.dc_sweep(Default::default()).unwrap();
    assert!(sweep.next_point().unwrap().is_some());
    assert!(matches!(sweep.next_point(),
        Err(SweepError::Point(SourceValue::Voltage(v), SolveError::Arithmetic)) if v.into_base() == 1e308
    ));
    assert!(sweep.next_point().unwrap().is_none());
}
