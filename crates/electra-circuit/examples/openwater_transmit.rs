//! Transmit path of the Open-LIFU module from its published schematic.
//!
//! Source: github.com/OpenwaterHealth/openlifu-electrical, commit bba984d,
//! 710-00003 (TX7332 board) and 710-00001 (array flex). Component values are facts
//! read from those files; no drawing or layout is copied. The element size,
//! frequencies, supply and pressure per volt come from openlifu-sample-database
//! and document ER-00015, the 66 % pulse duty from openlifu-sdk.
//!
//! Openwater publishes no equivalent circuit of the element, so its values are
//! computed here from size and material. `ASSUMED` marks every value that is
//! not in the published files.
use aequitas::systems::si::quantities::{AcousticImpedance, Area, MassDensity, Velocity};
use electra_ac::{
    Length, Permittivity,
    piezo::{BvdLoad, Faces, Plate, PlateMode, PlateSpec},
};
use electra_circuit::{
    Dimensionless, ElectricCurrent, ElectricPotential, ElectricalImpedance,
    transient::{
        Capacitance, Inductance, Time,
        circuit::{CircuitError, Element, GROUND, Node, SwitchedNetlist},
    },
};
use std::{error::Error, f64::consts::TAU};

/// Channels of one module, all in phase: the worst case for the supply.
const CHANNELS: f64 = 64.;
/// Supply of the console, plus and minus (V).
const SUPPLY: f64 = 60.;
/// TX7332 pulse and ground-clamp current limits, ti.com/product/TX7332 (A).
const PULSE_LIMIT: f64 = 1.2;
const CLAMP_LIMIT: f64 = 0.5;
/// ASSUMED on-resistance of pulser and clamp; the public data page gives none.
const ON: f64 = 10.;
/// ASSUMED board, connector and flex capacitance of one channel.
const TRACE: f64 = 15e-12;
/// ASSUMED cable from the console: resistance and inductance.
const CABLE: (f64, f64) = (0.1, 500e-9);
/// ASSUMED board path from the 1 uF capacitors to the chips: resistance and a range
/// of inductance. The gates switch at once, so the ripple is an upper estimate.
const BOARD: f64 = 0.02;
const PATH: [f64; 3] = [0.5e-9, 2e-9, 5e-9];
/// C152 to C158: three 1 uF capacitors on each rail.
const BULK: f64 = 3e-6;
/// Each rail has 14 small capacitors labelled 0.1 uF and 2 labelled 0.22 uF in the
/// schematic. The parts list contradicts itself for the 14: the text says 1000 pF and
/// the part number is a 100 pF part. It gives 220 pF for the 2. The capacitors
/// between each rail and the floating supply pins of the chips are left out.
const LOCAL: [(&str, f64); 3] = [
    ("schematic labels", 14. * 0.1e-6 + 2. * 0.22e-6),
    ("parts list text", 14. * 1000e-12 + 2. * 220e-12),
    ("part numbers", 14. * 100e-12 + 2. * 220e-12),
];
const DUTY: f64 = 0.66;

struct Array {
    name: &'static str,
    frequency: f64,
    /// Published surface pressure per volt of supply (Pa/V).
    published: f64,
}
const ARRAYS: [Array; 2] = [
    Array {
        name: "155 kHz",
        frequency: 155e3,
        published: 2650.,
    },
    Array {
        name: "400 kHz",
        frequency: 400e3,
        published: 3500.,
    },
];

/// ASSUMED: PZT-4 pillar in its length mode (Jaffe, Cook and Jaffe, 1971), cut to
/// have its series resonance at the array frequency, with water in front and air
/// behind. `quality` lumps the losses that the files do not describe.
fn element(array: &Array, quality: f64) -> Result<(BvdLoad<2>, PlateMode, Plate), Box<dyn Error>> {
    let plate = |thickness: f64| {
        Plate::new(PlateSpec {
            area: Area::from_base(4.7e-3 * 4.7e-3),
            thickness: Length::from_base(thickness),
            density: MassDensity::from_base(7500.),
            velocity: Velocity::from_base(4100.),
            permittivity: Permittivity::from_base(663. * 8.854e-12),
            coupling: Dimensionless::from_base(0.70),
            quality: Dimensionless::from_base(quality),
        })
    };
    // The resonance falls with the thickness.
    let trial = plate(1e-2)?;
    let cut = 1e-2 * trial.series_resonance(0).into_base() / array.frequency;
    let plate = plate(cut)?;
    let faces = Faces {
        front: AcousticImpedance::from_base(1.5e6),
        ..Faces::default()
    };
    Ok((plate.bvd(faces)?, plate.mode(0, faces)?, plate))
}

/// `count` equal channels in phase act as one with scaled parts.
fn joined(load: &BvdLoad<2>, count: f64) -> Result<BvdLoad<2>, Box<dyn Error>> {
    let modes = load.modes().map(|mut m| {
        m.resistance *= 1. / count;
        m.inductance *= 1. / count;
        m.capacitance *= count;
        m
    });
    Ok(BvdLoad::with_modes(load.clamped() * count, modes)?)
}

struct Report {
    pressure: f64,
    peak: f64,
    ripple: f64,
    supplied: f64,
    pulser: f64,
    motion: f64,
    limited: bool,
}

fn drive(
    array: &Array,
    load: &BvdLoad<2>,
    mode: &PlateMode,
    (local, path): (f64, f64),
) -> Result<Report, Box<dyn Error>> {
    let ohm = ElectricalImpedance::from_base;
    let henry = Inductance::from_base;
    let mut net = SwitchedNetlist::new();
    let mut supplies = Vec::new();
    let mut rail = |net: &mut SwitchedNetlist, volts: f64| -> Result<Node, CircuitError> {
        let [console, a, bulk, b, chip] = [(); 5].map(|()| net.node());
        supplies.push(net.voltage(console, GROUND, ElectricPotential::from_base(volts))?);
        net.resistor(console, a, ohm(CABLE.0))?;
        net.inductor(a, bulk, henry(CABLE.1))?;
        net.capacitor(bulk, GROUND, Capacitance::from_base(BULK))?;
        net.resistor(bulk, b, ohm(BOARD))?;
        net.inductor(b, chip, henry(path))?;
        net.capacitor(chip, GROUND, Capacitance::from_base(local))?;
        Ok(chip)
    };
    let plus = rail(&mut net, SUPPLY)?;
    let minus = rail(&mut net, -SUPPLY)?;
    let out = net.node();
    let on = ohm(ON / CHANNELS);
    let limit = |amps: f64| ElectricCurrent::from_base(amps * CHANNELS);
    let up = net.limited_switch(plus, out, on, limit(PULSE_LIMIT))?;
    let down = net.limited_switch(minus, out, on, limit(PULSE_LIMIT))?;
    let clamp = net.limited_switch(out, GROUND, on, limit(CLAMP_LIMIT))?;
    let piezo = net.piezo(out, GROUND, &joined(load, CHANNELS)?)?;
    net.capacitor(out, GROUND, Capacitance::from_base(TRACE * CHANNELS))?;

    let circuit = net.prepare::<13>()?;
    let period = 1. / array.frequency;
    let pulse = Time::from_base(0.5 * DUTY * period);
    let rest = Time::from_base(0.5 * (1. - DUTY) * period);
    let pattern = [
        (circuit.gates(&[up]), pulse),
        (circuit.gates(&[clamp]), rest),
        (circuit.gates(&[down]), pulse),
        (circuit.gates(&[clamp]), rest),
    ];
    let orbit = circuit.periodic(&pattern, circuit.rest())?;

    // Fundamental of the motional current, peak output current and rail ripple.
    let (mut real, mut imaginary, mut time) = (0., 0., 0.);
    let (mut peak, mut limited) = (0_f64, false);
    let mut span = (f64::INFINITY, f64::NEG_INFINITY);
    for interval in orbit.intervals() {
        let steps = 400;
        let dt = interval.duration.into_base() / f64::from(steps);
        let motion = interval.phase.current(piezo.motion[0])?;
        let parts = [up, down, clamp].map(|s| interval.phase.current(s));
        let level = interval.phase.voltage(plus, GROUND)?;
        for k in 0..steps {
            let at = (f64::from(k) + 0.5) * dt;
            let x = interval.state(Time::from_base(at))?;
            let angle = TAU * array.frequency * (time + at);
            let i = motion.at(&x).into_base();
            real += i * angle.cos() * dt;
            imaginary += i * angle.sin() * dt;
            for part in &parts {
                let amps = part.as_ref().map_err(|e| *e)?.at(&x).into_base();
                peak = peak.max(amps.abs());
            }
            let v = level.at(&x).into_base();
            span = (span.0.min(v), span.1.max(v));
        }
        limited |= [up, down, clamp].iter().any(|&s| {
            use electra_circuit::transient::circuit::SwitchState::{Forward, Reverse};
            matches!(interval.phase.conduction().switch(s), Forward | Reverse)
        });
        time += interval.duration.into_base();
    }
    let amplitude = 2. / period * f64::hypot(real, imaginary) / CHANNELS;
    let watts = |part: Element| -> Result<f64, CircuitError> { Ok(orbit.power(part)?.into_base()) };
    let mut supplied = 0.;
    for s in supplies {
        supplied -= watts(s.into())?;
    }
    let mut motional = 0.;
    for r in piezo.loss.into_iter().flatten() {
        motional += watts(r.into())?;
    }
    Ok(Report {
        pressure: mode.front_pressure.into_base() * amplitude / SUPPLY,
        peak: peak / CHANNELS,
        ripple: span.1 - span.0,
        supplied,
        pulser: watts(up.into())? + watts(down.into())? + watts(clamp.into())?,
        motion: motional,
        limited,
    })
}

fn main() -> Result<(), Box<dyn Error>> {
    println!(
        "array,quality,thickness_mm,C0_pF,Cm_pF,Lm_uH,Rm_ohm,local_caps,path_nH,Pa_per_V,published_Pa_per_V,peak_A_per_channel,at_limit,rail_ripple_V,supply_W,pulser_W,element_W"
    );
    for array in &ARRAYS {
        // The loss that reproduces the published pressure per volt, beside a low-loss element.
        let pressure = |q: f64| -> Result<f64, Box<dyn Error>> {
            let (load, mode, _) = element(array, q)?;
            Ok(drive(array, &load, &mode, (LOCAL[0].1, PATH[1]))?.pressure)
        };
        let (mut low, mut high) = (0.5_f64, 500_f64);
        for _ in 0..40 {
            let q = (low * high).sqrt();
            if pressure(q)? < array.published {
                low = q;
            } else {
                high = q;
            }
        }
        for quality in [500., (low * high).sqrt()] {
            let (load, mode, plate) = element(array, quality)?;
            let cases = LOCAL.into_iter().flat_map(|c| PATH.map(|p| (c, p)));
            for ((label, local), path) in cases {
                let r = drive(array, &load, &mode, (local, path))?;
                let m = load.modes()[0];
                println!(
                    "{},{:.3},{:.2},{:.1},{:.1},{:.0},{:.0},{label},{},{:.0},{:.0},{:.3},{},{:.3},{:.2},{:.2},{:.2}",
                    array.name,
                    quality,
                    plate.spec().thickness.into_base() * 1e3,
                    load.clamped().into_base() * 1e12,
                    m.capacitance.into_base() * 1e12,
                    m.inductance.into_base() * 1e6,
                    m.resistance.into_base(),
                    path * 1e9,
                    r.pressure,
                    array.published,
                    r.peak,
                    r.limited,
                    r.ripple,
                    r.supplied,
                    r.pulser,
                    r.motion,
                );
            }
        }
    }
    Ok(())
}
