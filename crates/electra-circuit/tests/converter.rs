//! Steady state of converters against closed forms and ngspice.
use electra_circuit::transient::power::{
    Converter, ConverterError, ConverterPoint, PowerSwitch, Rectifier, Topology,
};
use electra_circuit::transient::{Capacitance, Inductance, Time};
use electra_circuit::{ElectricCurrent, ElectricPotential, ElectricalImpedance, Frequency};

fn ohm(v: f64) -> ElectricalImpedance {
    ElectricalImpedance::from_base(v)
}
fn volt(v: f64) -> ElectricPotential {
    ElectricPotential::from_base(v)
}
fn ampere(v: f64) -> ElectricCurrent {
    ElectricCurrent::from_base(v)
}
fn switch(on: f64) -> PowerSwitch {
    PowerSwitch {
        on: ohm(on),
        gate: Default::default(),
    }
}

/// 12 V to 3.3 V with a diode, without losses besides those of conduction.
fn buck(load: f64) -> Converter {
    Converter {
        topology: Topology::Buck,
        input: volt(12.),
        output: volt(3.3),
        load: ampere(load),
        frequency: Frequency::from_base(500e3),
        inductance: Inductance::from_base(10e-6),
        winding: ohm(0.03),
        capacitance: Capacitance::from_base(100e-6),
        control: switch(0.08),
        edge: Time::default(),
        rectifier: Rectifier::Diode {
            drop: volt(0.4),
            on: ohm(0.04),
        },
        drive: volt(0.),
        quiescent: ampere(0.),
    }
}

fn close(value: f64, expected: f64, relative: f64) {
    let error = (value / expected - 1.).abs();
    assert!(error < relative, "{value} is {error:e} off {expected}");
}

/// Losses of continuous conduction from the mean square of a triangle on the load current.
fn triangle(converter: &Converter, point: &ConverterPoint) {
    let duty = point.duty.into_base();
    let [least, most] = point.inductor.map(ElectricCurrent::into_base);
    let mean = 0.5 * (least + most);
    let square = mean * mean + (most - least).powi(2) / 12.;
    close(
        point.winding.into_base(),
        converter.winding.into_base() * square,
        1e-3,
    );
    close(
        point.control.into_base(),
        converter.control.on.into_base() * square * duty,
        1e-3,
    );
    let Rectifier::Diode { drop, on } = converter.rectifier else {
        unreachable!()
    };
    let diode = (drop.into_base() * mean + on.into_base() * square) * (1. - duty);
    close(point.rectifier.into_base(), diode, 1e-3);
}

#[test]
fn continuous_conduction_follows_the_triangle() {
    let step_down = buck(2.);
    let point = step_down.steady().unwrap();
    close(point.delivered.into_base(), 6.6, 1e-7);
    let [least, most] = point.inductor.map(ElectricCurrent::into_base);
    close(0.5 * (least + most), 2., 1e-3);
    triangle(&step_down, &point);

    let step_up = boost(0.8);
    let point = step_up.steady().unwrap();
    close(point.delivered.into_base(), 9.6, 1e-7);
    triangle(&step_up, &point);
    // The mean inductor current is the input current.
    let [least, most] = point.inductor.map(ElectricCurrent::into_base);
    let taken = (point.delivered + point.loss()).into_base();
    close(0.5 * (least + most), taken / 5., 1e-3);
}

#[test]
fn a_buck_agrees_with_ngspice() {
    // ngspice 42, 8 ms with steps of 2 ns, at the duty cycle found here and with a voltage
    // source and a switch as the diode. Its edges last 1 ns.
    let point = buck(2.).steady().unwrap();
    let taken = (point.delivered + point.loss()).into_base() / 12.;
    close(taken, 0.623_425_1, 3e-4);
    let [least, most] = point.inductor.map(ElectricCurrent::into_base);
    close(least, 1.735_761, 1e-4);
    close(most, 2.264_435, 1e-4);
    close((point.winding.into_base() / 0.03).sqrt(), 2.005_72, 1e-4);
}

#[test]
fn discontinuous_conduction_has_the_duty_of_the_closed_form() {
    // Nearly without losses. M = 2 / (1 + sqrt(1 + 4 K / D²)) with K = 2 L f / R gives
    // D = M sqrt(K / (1 - M)).
    let mut light = buck(0.02);
    light.control = switch(1e-6);
    light.winding = ohm(1e-6);
    light.rectifier = Rectifier::Diode {
        drop: volt(0.),
        on: ohm(1e-6),
    };
    light.capacitance = Capacitance::from_base(10e-3);
    let point = light.steady().unwrap();
    let k = 2. * 10e-6 * 500e3 / (3.3 / 0.02);
    let ratio: f64 = 3.3 / 12.;
    close(
        point.duty.into_base(),
        ratio * (k / (1. - ratio)).sqrt(),
        1e-4,
    );
    assert!(point.inductor[0].into_base().abs() < 1e-9);
}

/// Step-up converter from 5 V to 12 V with a diode.
fn boost(load: f64) -> Converter {
    Converter {
        topology: Topology::Boost,
        input: volt(5.),
        output: volt(12.),
        ..buck(load)
    }
}

#[test]
fn a_light_load_has_the_duty_of_its_current_pulse() {
    // The pulse takes the charge I / f to the output: D = sqrt(2 L f I (V + d - V_in)) / V_in for
    // a step-up converter, and with V_in - V and V_in + d in the place of V_in for a step-down one.
    for load in [30e-3, 10e-3, 1e-3, 1e-5, 1e-7] {
        let pulse = 2. * 10e-6 * 500e3 * load;
        let up = boost(load).steady().unwrap();
        close(up.duty.into_base(), (pulse * 7.4).sqrt() / 5., 5e-3);
        close(up.delivered.into_base(), 12. * load, 1e-7);
        let down = buck(load).steady().unwrap();
        close(
            down.duty.into_base(),
            (pulse * 3.7 / (8.7 * 12.4)).sqrt(),
            5e-3,
        );
        assert!(up.inductor[0].into_base().abs() < 1e-9);
    }
}

#[test]
fn a_ripple_beyond_the_load_moves_the_output() {
    // The load is far too small to discharge the output, and the inductor swings by 2.4 A. The
    // losses of an independent solver at two loads.
    let gated = |on| PowerSwitch {
        on: ohm(on),
        gate: aequitas::systems::si::quantities::ElectricCharge::from_base(5e-9),
    };
    let heat = |load| {
        let converter = Converter {
            load: ampere(load),
            frequency: Frequency::from_base(100e3),
            capacitance: Capacitance::from_base(10e-6),
            control: gated(0.12),
            edge: Time::from_base(10e-9),
            drive: volt(5.),
            rectifier: Rectifier::Synchronous {
                switch: gated(0.07),
                body: volt(0.7),
                dead: Time::from_base(20e-9),
            },
            ..buck(1.)
        };
        converter.steady().unwrap().loss().into_base()
    };
    close(heat(33.7e-6), 79.13e-3, 2e-3);
    close(heat(32.3e-6), 79.18e-3, 2e-3);
}

#[test]
fn every_load_that_the_resistances_allow_is_found() {
    // Two cases close to the largest output of a step-up converter, with a rectifier of much more
    // resistance than the switch.
    let far = Converter {
        input: volt(12.),
        output: volt(400.),
        inductance: Inductance::from_base(100e-6),
        control: switch(0.01),
        winding: ohm(0.02),
        rectifier: Rectifier::Diode {
            drop: volt(0.),
            on: ohm(1.),
        },
        ..boost(0.5)
    };
    close(far.steady().unwrap().duty.into_base(), 0.9726, 1e-3);
    // The largest load current of the mean model is V_in² / (4 V (r_L + r)) without a
    // difference between the two resistances.
    let limit = |load| {
        let mut converter = boost(load);
        converter.control = switch(0.05);
        converter.winding = ohm(0.05);
        converter.rectifier = Rectifier::Diode {
            drop: volt(0.),
            on: ohm(0.05),
        };
        converter.steady().map(|_| ())
    };
    let most = 25. / (4. * 12. * 0.1);
    assert_eq!(limit(0.98 * most), Ok(()));
    assert_eq!(limit(1.02 * most), Err(ConverterError::Duty));
    // Dead times of 40 % of the period, in which the body diodes carry the current of a light load.
    let mut idle = boost(1e-4);
    idle.frequency = Frequency::from_base(1e6);
    idle.inductance = Inductance::from_base(47e-6);
    idle.rectifier = Rectifier::Synchronous {
        switch: switch(0.05),
        body: volt(0.7),
        dead: Time::from_base(200e-9),
    };
    close(idle.steady().unwrap().delivered.into_base(), 1.2e-3, 1e-5);
    // Ratios, loads and inductors over several decades, with both rectifiers.
    let both = [
        Rectifier::Diode {
            drop: volt(0.5),
            on: ohm(0.02),
        },
        Rectifier::Synchronous {
            switch: switch(0.02),
            body: volt(0.7),
            dead: Time::from_base(20e-9),
        },
    ];
    for rectifier in both {
        for k in 0..240 {
            let part = |n: usize, of: usize| ((k / n) % of) as f64;
            let load = 2e-3 * 10_f64.powf(part(1, 4));
            let ratio = [0.1, 0.4, 0.8, 1.3, 3.][(k / 4) % 5];
            let converter = Converter {
                topology: if ratio < 1. {
                    Topology::Buck
                } else {
                    Topology::Boost
                },
                output: volt(12. * ratio),
                inductance: Inductance::from_base(1e-6 * 10_f64.powf(part(20, 3))),
                capacitance: Capacitance::from_base(10e-6 * 10_f64.powf(part(60, 4))),
                rectifier,
                winding: ohm(0.01),
                control: switch(0.02),
                ..buck(load)
            };
            let point = converter.steady().map_err(|e| (e, converter)).unwrap();
            let [least, most] = point.inductor.map(ElectricCurrent::into_base);
            let size = ((most - least) / load).max(1.);
            close(point.delivered.into_base(), 12. * ratio * load, 1e-7 * size);
        }
    }
}

#[test]
fn a_synchronous_switch_carries_the_current_and_its_body_diode_the_dead_times() {
    let mut converter = buck(2.);
    let dead = 40e-9;
    converter.rectifier = Rectifier::Synchronous {
        switch: switch(0.04),
        body: volt(0.7),
        dead: Time::from_base(dead),
    };
    let point = converter.steady().unwrap();
    let duty = point.duty.into_base();
    let [least, most] = point.inductor.map(ElectricCurrent::into_base);
    let share = dead * 500e3;
    let square = 4. + (most - least).powi(2) / 12.;
    // Each dead time has the current of its edge, and 10 mΩ in the body diode.
    let body = |i: f64| (0.7 * i + 0.01 * i * i) * share;
    let expected = 0.04 * square * (1. - duty - 2. * share) + body(least) + body(most);
    close(point.rectifier.into_base(), expected, 2e-3);
    // The current of a light load turns around, and the converter still holds the output.
    converter.load = ampere(0.05);
    let light = converter.steady().unwrap();
    assert!(light.inductor[0].into_base() < -0.15);
    close(light.delivered.into_base(), 0.165, 1e-7);
}

#[test]
fn edges_gates_and_control_add_their_share() {
    let mut converter = buck(2.);
    converter.edge = Time::from_base(20e-9);
    converter.drive = volt(5.);
    converter.quiescent = ampere(1e-3);
    converter.control.gate = aequitas::systems::si::quantities::ElectricCharge::from_base(10e-9);
    let point = converter.steady().unwrap();
    // The two edges have the lowest and the highest current, together twice the mean.
    close(
        point.switching.into_base(),
        0.5 * 12. * 4. * 20e-9 * 500e3,
        1e-3,
    );
    // A current that flows back costs the edge at which the second transistor opens, also if it
    // has changed or ended when the control switch closes.
    for (dead, inductance) in [(0., 10e-6), (50e-9, 1e-6), (50e-9, 10e-6)] {
        let mut light = converter;
        light.load = ampere(0.01);
        light.inductance = Inductance::from_base(inductance);
        light.rectifier = Rectifier::Synchronous {
            switch: switch(0.04),
            body: volt(0.7),
            dead: Time::from_base(dead),
        };
        let turned = light.steady().unwrap();
        let [least, most] = turned.inductor.map(ElectricCurrent::into_base);
        assert!(least < 0. && most > 0.);
        close(
            turned.switching.into_base(),
            0.5 * 12. * (most - least) * 20e-9 * 500e3,
            1e-6,
        );
    }
    close(point.gates.into_base(), 10e-9 * 5. * 500e3, 1e-12);
    close(point.quiescent.into_base(), 0.012, 1e-12);
    let sum = 6.6 / (6.6 + point.loss().into_base());
    close(point.efficiency().into_base(), sum, 1e-7);
}

#[test]
fn a_voltage_out_of_reach_is_refused() {
    let change = |change: &dyn Fn(&mut Converter)| {
        let mut converter = buck(1.);
        change(&mut converter);
        converter.steady().map(|_| ())
    };
    // The drops leave less than 11.95 V, and a boost has a largest output for each load.
    assert_eq!(
        change(&|c| c.output = volt(11.95)),
        Err(ConverterError::Duty)
    );
    let up = |c: &mut Converter| {
        c.topology = Topology::Boost;
        c.output = volt(60.);
        c.load = ampere(8.);
    };
    assert_eq!(change(&up), Err(ConverterError::Duty));
    for wrong in [
        (&|c: &mut Converter| c.output = volt(13.)) as &dyn Fn(&mut Converter),
        &|c| c.load = ampere(0.),
        &|c| c.edge = Time::from_base(-1.),
        &|c| c.frequency = Frequency::from_base(f64::NAN),
        &|c| {
            c.rectifier = Rectifier::Synchronous {
                switch: switch(0.1),
                body: volt(0.7),
                dead: Time::from_base(1e-6),
            }
        },
    ] {
        assert_eq!(change(wrong), Err(ConverterError::Input));
    }
}
