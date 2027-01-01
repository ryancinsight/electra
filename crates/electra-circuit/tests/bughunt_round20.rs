//! Regression tests for Round 20 `electra-circuit` fixes (R20-1, R20-10, R20-14).

use std::sync::Arc;

use aequitas::systems::si::quantities::{Frequency, ThermodynamicTemperature};
use electra_circuit::nonlinear::{
    AddedNoise, FlickerNoise, NewtonOptions, NoiseSpec, NonlinearCircuit,
};
use electra_circuit::parse;
use electra_circuit::semiconductor::{
    CompactAdapter, CompactModelPlugin, DynCompactCharge, DynCompactLoad, PluginNoiseSource,
    Psp103, Psp103Spec,
};

/// Minimal 2-terminal nonlinear resistor plugin for testing `ideal.rs` (`R20-10`)
/// and flicker noise label disambiguation (`R20-14`).
struct TwoTermPlugin {
    g: f64,
    mode: NoiseMode,
}

#[derive(Clone, Copy)]
enum NoiseMode {
    None,
    SingleCombinedNonChTh,
    MultiCombined,
    MultiExternal,
}

impl CompactModelPlugin for TwoTermPlugin {
    fn model_name(&self) -> &'static str {
        "two_term_r20"
    }

    fn num_terminals(&self) -> usize {
        2
    }

    fn paths(&self) -> &[[usize; 2]] {
        &[[0, 1]]
    }

    fn junctions(&self) -> &[[usize; 2]] {
        &[]
    }

    fn stores(&self) -> &[[usize; 2]] {
        &[]
    }

    fn load(&self, volts: &[f64]) -> Option<DynCompactLoad> {
        let mut out = DynCompactLoad::zeros(2);
        self.load_into(volts, &mut out)?;
        Some(out)
    }

    fn load_into(&self, volts: &[f64], out: &mut DynCompactLoad) -> Option<()> {
        let v = volts[0] - volts[1];
        let i = self.g * v;
        out.reset(2);
        out.currents[0] = i;
        out.currents[1] = -i;
        out.jacobian[0] = self.g;
        out.jacobian[1] = -self.g;
        out.jacobian[2] = -self.g;
        out.jacobian[3] = self.g;
        Some(())
    }

    fn stored(&self, volts: &[f64]) -> Option<DynCompactCharge> {
        let mut out = DynCompactCharge::default();
        self.stored_into(volts, &mut out)?;
        Some(out)
    }

    fn stored_into(&self, _volts: &[f64], out: &mut DynCompactCharge) -> Option<()> {
        out.reset(2, 0);
        Some(())
    }

    fn noise_sources(
        &self,
        _volts: &[f64],
        _temperature: ThermodynamicTemperature,
    ) -> Vec<PluginNoiseSource> {
        match self.mode {
            NoiseMode::None => Vec::new(),
            NoiseMode::SingleCombinedNonChTh => vec![PluginNoiseSource {
                label: "ib_shot",
                terminals: [0, 1],
                white_psd_a2_per_hz: 1e-22,
                flicker_current_a: 1e-3,
                flicker_psd_1hz: 1e-18,
                flicker_exp: 1.0,
            }],
            NoiseMode::MultiCombined => vec![
                PluginNoiseSource {
                    label: "ch_a",
                    terminals: [0, 1],
                    white_psd_a2_per_hz: 1e-22,
                    flicker_current_a: 1e-3,
                    flicker_psd_1hz: 2e-18,
                    flicker_exp: 1.0,
                },
                PluginNoiseSource {
                    label: "ch_b",
                    terminals: [0, 1],
                    white_psd_a2_per_hz: 3e-22,
                    flicker_current_a: 1e-3,
                    flicker_psd_1hz: 5e-18,
                    flicker_exp: 1.0,
                },
            ],
            NoiseMode::MultiExternal => vec![
                PluginNoiseSource::white("branch_a", [0, 1], 1e-22, 1e-3),
                PluginNoiseSource::white("branch_b", [0, 1], 2e-22, 2e-3),
            ],
        }
    }
}

const DIVIDER_DECK: &str = "\
* R20 two-terminal plugin divider
V1 in 0 1.0
R1 in out 1k
.end
";

#[test]
fn r20_1_compact_adapter_limit_guards_mismatched_slice_lengths() {
    let psp = Psp103::new(
        &Psp103Spec::default(),
        ThermodynamicTemperature::from_base(300.15),
    )
    .unwrap();
    let adapter = CompactAdapter::new(psp, "psp_r20");

    // Mismatched `out.len() != new.len()` must return cleanly without panicking.
    let new_short = [0.5, 0.8];
    let old_short = [0.0, 0.0];
    let mut out_different = [42.0, 43.0, 44.0];
    adapter.limit(&new_short, &old_short, &mut out_different);
    assert_eq!(out_different, [42.0, 43.0, 44.0]);

    // Matching `out.len() == new.len() != N` copies `new` into `out` without panicking.
    let mut out_same = [0.0, 0.0];
    adapter.limit(&new_short, &old_short, &mut out_same);
    assert_eq!(out_same, new_short);
}

#[test]
fn r20_10_two_terminal_plugin_ideals_does_not_panic() {
    let mut ckt = NonlinearCircuit::new(parse(DIVIDER_DECK).unwrap());
    ckt.compact_model(
        "U1",
        &["out", "0"],
        Arc::new(TwoTermPlugin {
            g: 1e-3,
            mode: NoiseMode::None,
        }),
    )
    .expect("2-terminal plugin registration succeeds");

    // Must not panic in controls(), feeds(), or ways() when external_terminals == 2.
    let ideals = ckt.ideals();
    assert!(ideals.is_empty());

    let dc = ckt
        .operating_point(NewtonOptions::default())
        .expect("2-terminal plugin DC solve succeeds");
    assert!((dc.voltage("out").unwrap().into_base() - 0.5).abs() < 1e-12);
}

#[test]
fn r20_14_plugin_flicker_label_single_and_multi_disambiguation() {
    let temp = ThermodynamicTemperature::from_base(300.0);
    let spec = NoiseSpec {
        output_positive: "out".into(),
        output_negative: None,
        input_source: Some("V1".into()),
        temperature: temp,
    };
    let freqs = [Frequency::from_base(10.0), Frequency::from_base(1e4)];

    // 1. Single combined white+flicker source with non-`ch_th` label (e.g. `ib_shot`) must emit
    //    `U1:ib_shot` for white and `U1:flicker` for flicker without label collision.
    let mut ckt1 = NonlinearCircuit::new(parse(DIVIDER_DECK).unwrap());
    ckt1.compact_model(
        "U1",
        &["out", "0"],
        Arc::new(TwoTermPlugin {
            g: 1e-3,
            mode: NoiseMode::SingleCombinedNonChTh,
        }),
    )
    .unwrap();
    let ac1 = ckt1.small_signal(NewtonOptions::default()).unwrap();
    let ns1 = ac1.noise_sweep(&spec, &freqs).unwrap();
    let labels1: Vec<&str> = ns1.points[0]
        .contributions
        .iter()
        .map(|(l, _)| l.as_str())
        .collect();
    assert!(
        labels1.contains(&"U1:ib_shot"),
        "expected U1:ib_shot white noise, got {labels1:?}"
    );
    assert!(
        labels1.contains(&"U1:flicker"),
        "expected U1:flicker for single combined flicker source, got {labels1:?}"
    );
    assert_eq!(
        labels1.iter().filter(|&&l| l == "U1:ib_shot").count(),
        1,
        "white and flicker labels must not collide: {labels1:?}"
    );

    // 2. Multiple model-internal flicker sources on the same plugin disambiguate as `{name}:{label}:flicker`.
    let mut ckt2 = NonlinearCircuit::new(parse(DIVIDER_DECK).unwrap());
    ckt2.compact_model(
        "U2",
        &["out", "0"],
        Arc::new(TwoTermPlugin {
            g: 1e-3,
            mode: NoiseMode::MultiCombined,
        }),
    )
    .unwrap();
    let ac2 = ckt2.small_signal(NewtonOptions::default()).unwrap();
    let ns2 = ac2.noise_sweep(&spec, &freqs).unwrap();
    let labels2: Vec<&str> = ns2.points[0]
        .contributions
        .iter()
        .map(|(l, _)| l.as_str())
        .collect();
    assert!(
        labels2.contains(&"U2:ch_a:flicker") && labels2.contains(&"U2:ch_b:flicker"),
        "expected disambiguated multi-flicker labels, got {labels2:?}"
    );

    // 3. Multiple external KF/AF flicker sources on the same plugin also disambiguate as `{name}:{label}:flicker`.
    let mut ckt3 = NonlinearCircuit::new(parse(DIVIDER_DECK).unwrap());
    ckt3.compact_model(
        "U3",
        &["out", "0"],
        Arc::new(TwoTermPlugin {
            g: 1e-3,
            mode: NoiseMode::MultiExternal,
        }),
    )
    .unwrap();
    let ac3 = ckt3.small_signal(NewtonOptions::default()).unwrap();
    let ns3 = ac3
        .noise_sweep_with(
            &spec,
            &AddedNoise {
                flicker: &[FlickerNoise {
                    device_name: "U3".into(),
                    kf: 1e-18,
                    af: 1.0,
                }],
                generators: &[],
            },
            &freqs,
        )
        .unwrap();
    let labels3: Vec<&str> = ns3.points[0]
        .contributions
        .iter()
        .map(|(l, _)| l.as_str())
        .collect();
    assert!(
        labels3.contains(&"U3:branch_a:flicker") && labels3.contains(&"U3:branch_b:flicker"),
        "expected disambiguated multi-external-flicker labels, got {labels3:?}"
    );
}
