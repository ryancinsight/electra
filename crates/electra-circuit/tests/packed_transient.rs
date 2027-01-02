//! Differential checks against owned outputs plus independent RC and winding references.
use electra_circuit::{
    Dimensionless, ElectricPotential, MeasureError, MeasureValue, PackedTransient, StlExpr,
    StlFormula, StlPredicate, StlValue, TranMeasure, TranSignal, Transient,
    nonlinear::{NonlinearCircuit, TransientAccuracy},
    parse, parse_nonlinear,
    raw::RawFile,
};

fn identical(a: &Transient, b: &PackedTransient) {
    assert_eq!(a.stats, b.stats);
    assert_eq!(a.step, b.step);
    assert_eq!(
        a.residual_amperes.into_base().to_bits(),
        b.residual_amperes.into_base().to_bits()
    );
    assert_eq!(
        a.residual_volts.into_base().to_bits(),
        b.residual_volts.into_base().to_bits()
    );
    let rows = &b.samples;
    assert_eq!(a.samples.len(), rows.len());
    assert!(rows.get(rows.len()).is_none() && rows.get(usize::MAX).is_none());
    assert_eq!(rows.iter().rev().count(), rows.len());
    let (nodes, v) = rows.voltages();
    let (parts, i) = rows.currents();
    assert_eq!(
        (v.len(), i.len()),
        (nodes.len() * rows.len(), parts.len() * rows.len())
    );
    for (k, (x, y)) in a.samples.iter().zip(rows.iter()).enumerate() {
        assert_eq!(x.time.into_base().to_bits(), y.time.into_base().to_bits());
        assert_eq!(rows.times()[k], y.time);
        assert_eq!(x.volts.names(), y.volts.names());
        assert_eq!(x.amperes.names(), y.amperes.names());
        assert!(std::ptr::eq(nodes, y.volts.names()) && std::ptr::eq(parts, y.amperes.names()));
        assert!(std::ptr::eq(
            y.volts.values(),
            &v[k * nodes.len()..(k + 1) * nodes.len()]
        ));
        assert!(std::ptr::eq(
            y.amperes.values(),
            &i[k * parts.len()..(k + 1) * parts.len()]
        ));
        for (j, (_, q)) in x.volts.iter().enumerate() {
            assert_eq!(q.into_base().to_bits(), y.volts[j].into_base().to_bits());
        }
        for (j, (_, q)) in x.amperes.iter().enumerate() {
            assert_eq!(q.into_base().to_bits(), y.amperes[j].into_base().to_bits());
        }
    }
    let old = RawFile::from_transient("test", a);
    let new = RawFile::from_transient("test", b);
    assert_eq!(old, new);
    let bytes = |file: &RawFile| {
        let mut out = Vec::new();
        file.write_binary(&mut out).unwrap();
        out
    };
    assert_eq!(bytes(&old), bytes(&new));
}

const RC: &str = "V1 in 0 PULSE(0 1 0 1p 1p 10n 20n)
R1 in out 1k
C1 out 0 1p
.tran 10p 5n
.meas tran half when V(out)=0.5 rise=1
.meas tran peak max V(out)
.meas tran low min I(V1)
.meas tran span pp V(in,out)
.meas tran mean avg V(out) from=25p to=2.55n
.meas tran rms rms I(V1) from=25p to=2.55n
";

#[test]
fn both_integrators_preserve_measurements_and_temporal_logic() {
    let linear = parse(RC).unwrap();
    let diode = parse_nonlinear(&format!("{RC}D1 0 out DM\n.model DM D(IS=1e-16 N=1)\n")).unwrap();
    let predicate = StlPredicate::le(
        StlExpr::voltage("V(out)"),
        StlExpr::constant(StlValue::voltage(ElectricPotential::from_base(1.)).unwrap()),
    )
    .unwrap();
    let formula = StlFormula::predicate(predicate);
    for (a, b, limit) in [
        (
            linear.transient().unwrap(),
            linear.transient_packed().unwrap(),
            5e-3,
        ),
        (
            diode
                .transient(Default::default(), Default::default())
                .unwrap(),
            diode
                .transient_packed(Default::default(), Default::default())
                .unwrap(),
            1e-2,
        ),
    ] {
        identical(&a, &b);
        let result = b.measure_all(linear.tran_measures()).unwrap();
        assert_eq!(result, a.measure_all(linear.tran_measures()).unwrap());
        let MeasureValue::Time(half) = result[0].value else {
            panic!()
        };
        let error = (half.into_base() / (1e-9 * 2f64.ln()) - 1.).abs();
        eprintln!(
            "RC half crossing {} s, relative error {error:e}",
            half.into_base()
        );
        assert!(error < limit);
        assert_eq!(
            a.monitor_stl(&formula).unwrap().series(),
            b.monitor_stl(&formula).unwrap().series()
        );
        let owned = b.into_owned();
        assert_eq!(
            RawFile::from_transient("rc", &a),
            RawFile::from_transient("rc", &owned)
        );
    }
}

#[test]
fn watched_subsets_deduplicate_and_keep_deck_order() {
    let circuit = parse(RC).unwrap();
    let spec = circuit.tran_spec().unwrap();
    let net = NonlinearCircuit::new(circuit);
    let one = TranSignal::VoltageDiff("OUT".into(), "gnd".into());
    let current = TranSignal::Current("v1".into());
    let both = TranSignal::VoltageDiff("out".into(), "IN".into());
    let all = net.transient(Default::default()).unwrap();
    for signals in [
        vec![],
        vec![one.clone()],
        vec![current.clone()],
        vec![current, one.clone(), both, one],
    ] {
        let a = net
            .transient_watching(spec, Default::default(), Default::default(), &signals)
            .unwrap();
        let b = net
            .transient_packed_watching(spec, Default::default(), Default::default(), &signals)
            .unwrap();
        identical(&a, &b);
        for signal in signals {
            let m = TranMeasure::avg("mean", signal, None, None);
            assert_eq!(b.measure(&m).unwrap(), all.measure(&m).unwrap());
        }
        let missing = TranMeasure::avg("absent", TranSignal::Voltage("bad".into()), None, None);
        assert!(matches!(
            b.measure(&missing),
            Err(MeasureError::MissingSignal { .. })
        ));
    }
    for wrong in [
        TranSignal::Current("R1".into()),
        TranSignal::Voltage("unknown".into()),
    ] {
        assert!(
            net.transient_packed_watching(spec, Default::default(), Default::default(), &[wrong])
                .unwrap_err()
                .to_string()
                .contains("no signal")
        );
    }
}

#[test]
fn preserve_start_substeps_and_stop_at_jump() {
    let text =
        "V1 in 0 PWL(0 0 1m 0 1m 5 3m 5 3m 2)\nR1 in c 1k\nC1 c 0 1u\n.tran 0.1m 3m 0.25m 0.03m";
    let circuit = parse(text).unwrap();
    let linear = circuit.transient_packed().unwrap();
    identical(&circuit.transient().unwrap(), &linear);
    let net = NonlinearCircuit::new(circuit);
    let nonlinear = net.transient_packed(Default::default()).unwrap();
    identical(&net.transient(Default::default()).unwrap(), &nonlinear);
    for b in [linear, nonlinear] {
        assert_eq!(b.samples.len(), 28);
        assert!((b.samples.first().unwrap().time.into_base() - 0.0003).abs() < 1e-16);
        let last = b.samples.last().unwrap();
        assert_eq!(last.time.into_base(), 0.003);
        assert!((last.volts.get("in").unwrap().into_base() - 2.).abs() < 1e-7);
    }
}

#[test]
fn parsed_initial_conditions_reach_packed_output() {
    let deck = parse_nonlinear("R1 out 0 1k\nC1 out 0 1u\n.ic V(out)=2\n.tran 0.1m 1m").unwrap();
    let b = deck
        .transient_packed(Default::default(), Default::default())
        .unwrap();
    identical(
        &deck
            .transient(Default::default(), Default::default())
            .unwrap(),
        &b,
    );
    assert_eq!(
        b.samples
            .first()
            .unwrap()
            .volts
            .get("out")
            .unwrap()
            .into_base(),
        2.
    );
}

#[test]
fn packed_tank_starts_from_charge_and_flux_without_an_operating_point() {
    let deck = parse_nonlinear("L1 a 0 1m IC=1m\nC1 a 0 1n IC=1\n.tran 20n 20u uic").unwrap();
    let accuracy = TransientAccuracy::LINEAR;
    let owned = deck.transient(Default::default(), accuracy).unwrap();
    let packed = deck.transient_packed(Default::default(), accuracy).unwrap();
    identical(&owned, &packed);
    assert!(packed.samples.len() > 50);
    assert_eq!(packed.samples.first().unwrap().time.into_base(), 0.);
    // V(0) = 1 V, V'(0) = -I(0)/C = -1e6 V/s and 1/sqrt(LC) = 1e6 rad/s.
    for row in packed.samples.iter() {
        let phase = 1e6 * row.time.into_base();
        let voltage = row.volts.get("a").unwrap().into_base();
        assert!((voltage - (phase.cos() - phase.sin())).abs() < 2e-3);
    }
}

#[test]
fn matching_circuits_preserve_all_columns_and_solver_work() {
    for text in [
        include_str!("../../../examples/nonlinear/kpulse.cir"),
        include_str!("../../../examples/nonlinear/match220.cir"),
        include_str!("../../../examples/nonlinear/match1meg.cir"),
    ] {
        let deck = parse_nonlinear(text).unwrap();
        for accuracy in [
            TransientAccuracy::default(),
            TransientAccuracy {
                relative: Dimensionless::from_base(1e-8),
                ..TransientAccuracy::LINEAR
            },
        ] {
            let a = deck.transient(Default::default(), accuracy).unwrap();
            let b = deck.transient_packed(Default::default(), accuracy).unwrap();
            identical(&a, &b);
        }
    }
}
