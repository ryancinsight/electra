//! IBIS files as the specification has them.
use electra_ac::ElectricPotential;
use electra_ac::ibis::{IbisCorner, IbisFile, IbisModel};

const FILE: &str = "\
[IBIS Ver] 6.1
[Comment Char] !_char
[File Name] a.ibs ! with | inside
[Component] FIRST
[Pin] signal_name model_name
1 a DRV
[Component] SECOND
[Model] DRV
Model_type I/O
Vinl = 0.8V
C_comp 1.2pF 0.9pF 1600fF
[Voltage_Range] 3.3V 3.0V 3.6V
[POWER_Clamp_Reference] 5.0V 4.5V 5.5V
[GND Clamp Reference] -1 NA NA
[Pulldown]
-1.0 -20mA -16mA -24mA
0 0 NA 0
1.0V 20.0mA 16mA 24mA
[Pullup]
-1 20mA NA NA
1 -20mA NA NA
[GND_Clamp]
-1 -10m NA NA
0 0 NA NA
[Power Clamp]
-1 1.0E+1mA NA NA
0 0 NA NA
[Ramp]
dV/dt_r 2.20/1.10ns NA 2.4/600p
dV/dt_f 1.0/0.5n NA NA
R_load = 0.5kOhm
[Rising Waveform]
R_fixture = 50
0 0 0 0
[Add Submodel]
HOLD Non-Driving
[Submodel] HOLD
Submodel_type Bus_hold
[Pulldown]
-5 -100 NA NA
5 100 NA NA
[Model] LAST
Model_type Input
C_comp 1M NA NA
[End]
what follows is not read
";

fn volts(value: f64) -> ElectricPotential {
    ElectricPotential::from_base(value)
}

fn near(found: Option<f64>, exact: f64) {
    let found = found.unwrap();
    assert!(
        (found - exact).abs() < 1e-12 * exact.abs().max(1e-3),
        "{found} {exact}"
    );
}

type Current = fn(&IbisModel, IbisCorner, ElectricPotential) -> Option<electra_ac::ElectricCurrent>;

#[test]
fn units_references_and_corners_follow_the_specification() {
    let file = IbisFile::parse(FILE).unwrap();
    assert_eq!(file.components, ["FIRST", "SECOND"]);
    let names: Vec<_> = file
        .models
        .iter()
        .map(|model| model.name.as_str())
        .collect();
    assert_eq!(names, ["DRV", "LAST"]);
    // A capital M is mega.
    near(file.models[1].c_comp.typ, 1e6);
    let model = &file.models[0];
    near(model.c_comp.typ, 1.2e-12);
    near(model.c_comp.max, 1.6e-12);
    near(model.voltage_range.typ, 3.3);
    let ramp = model.ramp.unwrap();
    near(ramp.dv_dt_r.typ, 2e9);
    near(ramp.dv_dt_r.max, 4e9);
    near(Some(ramp.load), 500.);
    assert_eq!(model.ignored, ["vinl", "rising waveform", "add submodel"]);

    use IbisCorner::{Max, Min, Typ};
    let near = |current: Current, corner, pin, exact| {
        let found = current(model, corner, volts(pin));
        near(found.map(|current| current.into_base()), exact);
    };
    let down = IbisModel::pulldown_current;
    near(down, Typ, 0.5, 10e-3);
    // The row without a number is passed over, and not taken from the typical corner.
    near(down, Min, 0.5, 8e-3);
    near(down, Max, 2., 48e-3);
    // The pin is 0.3 V below the supply of each corner.
    let up = IbisModel::pullup_current;
    near(up, Typ, 3., -6e-3);
    near(up, Min, 2.7, -6e-3);
    near(up, Max, 3.3, -6e-3);
    // The clamps start at their own rails, -1 V and 5 V.
    let clamp = IbisModel::clamp_current;
    near(clamp, Typ, -1.5, -5e-3 + (-10e-3 * 6.5));
    near(clamp, Typ, 5.5, 5e-3 + 10e-3 * 6.5);
}

#[test]
fn emitter_coupled_logic_pulls_down_from_the_supply() {
    let text = "[IBIS Ver] 5.0\n[Model] A\nModel_type Output_ECL\n[Voltage Range] 5V NA NA\n[Pulldown Reference] -5V NA NA\n\
                [Pulldown]\n0 0 NA NA\n1.7 -5mA NA NA\n2 -10mA NA NA\n2 -10mA NA NA\n\
                [Ramp]\ndV/dt_r 1/1n NA/NA NA\n[End]\n";
    let model = &IbisFile::parse(text).unwrap().models[0];
    let current = model.pulldown_current(IbisCorner::Typ, volts(3.));
    near(current.map(|i| i.into_base()), -10e-3);
    // A row that is there twice does not flatten what lies beyond it.
    let current = model.pulldown_current(IbisCorner::Typ, volts(2.7));
    near(current.map(|i| i.into_base()), -15e-3);
    assert_eq!(model.ramp.unwrap().dv_dt_r.min, None);
}

#[test]
fn a_power_clamp_needs_a_supply() {
    let text = "[IBIS Ver] 5.0\n[Model] A\n[POWER Clamp]\n-1 1 NA NA\n0 0 NA NA\n[End]\n";
    let file = IbisFile::parse(text).unwrap();
    assert_eq!(
        file.models[0].clamp_current(IbisCorner::Typ, volts(1.)),
        None
    );
}

#[test]
fn what_cannot_be_read_is_an_error_with_its_line() {
    let cases = [
        ("C_comp 1.2q# NA NA", "1.2q#"),
        ("C_comp 5P NA NA", "small letter"),
        ("C_comp", "after a space"),
        ("[Pulldown]\n0 0 0 0 0", "typ, min and max"),
        ("[Pulldown]\n0 0 0 1,5", "1,5"),
        ("[Pulldown]\nNA 0 0 0", "voltage"),
        ("[Pulldown]\n0 0 0 0\n[Pulldown]", "twice"),
        ("[Ramp]\ndV/dt_r 1/0 NA NA", "ratio"),
        ("[Ramp]\ndV/dt_x 1/1n NA NA", "dV/dt_x"),
        ("[Voltage Range", "no end"),
        ("[Comment Char] #", "_char"),
        ("[Model] A", "twice"),
        ("[GND Clamp]\n-1 -10µA NA NA", "-10µA"),
        ("C_comp=5pF", "after a space"),
        ("C_comp 5pF NA NA\nC_comp 6pF NA NA", "twice"),
        ("[Voltage Range] 3 3 3\n[Voltage Range] 2 2 2", "twice"),
        (
            "[Pullup Reference] 3 3 3\n[Pullup Reference] 2 2 2",
            "twice",
        ),
        ("[Pulldown] 0 1 2 3", "next line"),
        (
            "[Pulldown]\n-1 NA -1 NA\n0 0 0 NA\n1 NA 1 NA",
            "two voltages",
        ),
        ("[Pulldown]\n[Pullup]\n0 0 0 0\n1 1 1 1", "without rows"),
        (
            "[Ramp]\ndV/dt_r 1/1 NA NA\n[Ramp]\ndV/dt_r 1/1 NA NA",
            "twice",
        ),
        ("[Pulldown]\n1 20mA NA NA", "two voltages"),
        ("[Pulldown]\n1 20mA NA NA\n1 30mA NA NA", "two voltages"),
    ];
    for (body, part) in cases {
        let error = IbisFile::parse(&format!("[IBIS Ver] 5.0\n[Model] A\n{body}\n[End]\n"));
        let message = error.unwrap_err().message;
        assert!(
            message.contains(part) && message.starts_with("line "),
            "{body}: {message}"
        );
    }
    let message = |text| IbisFile::parse(text).unwrap_err().message;
    assert!(message("[IBIS Ver] 5.0\n[Model] A\n").contains("[End]"));
    assert!(message("[Model] A\n[End]\n").contains("[IBIS Ver]"));
}
