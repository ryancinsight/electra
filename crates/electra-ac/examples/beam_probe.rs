//! Convergence probe for the bimorph beam solver (development aid).
use electra_ac::piezo::beam::{
    BeamLoad, Bimorph, BimorphSpec, ElectricalDrive, SolverConfig, Taper, blocked_force,
    critical_axial_load, solve,
};
use electra_ac::{
    ElasticModulus, ElectricPotential, Force, Length, LengthPerElectricPotential, Torque,
};

fn leo() -> Bimorph {
    Bimorph::new(BimorphSpec {
        length: Length::from_base(35.8e-3),
        width: Length::from_base(5e-3),
        piezo_modulus: ElasticModulus::from_base(1e12 / 15.0),
        substrate_modulus: ElasticModulus::from_base(0.0),
        piezo_strain_coefficient: LengthPerElectricPotential::from_base(260e-12),
        piezo_layer_root: Length::from_base(0.25e-3),
        substrate_root: Length::from_base(0.0),
        piezo_taper: Taper::Uniform,
        substrate_taper: Taper::Uniform,
    })
    .unwrap()
}

fn tapered(piezo: Taper, substrate: Taper) -> Bimorph {
    Bimorph::new(BimorphSpec {
        length: Length::from_base(100e-3),
        width: Length::from_base(10e-3),
        piezo_modulus: ElasticModulus::from_base(1e12 / 15.0),
        substrate_modulus: ElasticModulus::from_base(100e9),
        piezo_strain_coefficient: LengthPerElectricPotential::from_base(260e-12),
        piezo_layer_root: Length::from_base(0.25e-3),
        substrate_root: Length::from_base(0.5e-3),
        piezo_taper: piezo,
        substrate_taper: substrate,
    })
    .unwrap()
}

fn main() {
    let cfg = |intervals: usize, load_steps: usize| SolverConfig {
        intervals,
        load_steps,
    };
    // Case A: Leo free displacement. Reference w/L = 0.0055847419369541625.
    let beam = leo();
    let load = BeamLoad {
        drive: ElectricalDrive::VoltagePerLayer(ElectricPotential::from_base(50.0)),
        ..Default::default()
    };
    for (iv, st) in [(100, 100), (200, 100), (200, 400), (400, 400)] {
        let sol = solve(&beam, &load, &cfg(iv, st)).unwrap();
        let wbar = sol.tip_vertical().into_base() / 35.8e-3;
        println!(
            "A iv={iv} steps={st}: w/L={wbar:.12} err={:.3e}",
            wbar - 0.0055847419369541625
        );
    }
    // Case C: Pbar=1, Mbar=1. Reference w/L=0.6062054688272289 x/L=0.7093495436103215.
    let yi = beam.section(0.0).flexural_rigidity.into_base();
    let l = 35.8e-3;
    let load_c = BeamLoad {
        tip_force: Force::from_base(yi / (l * l)),
        tip_moment: Torque::from_base(yi / l),
        ..Default::default()
    };
    for (iv, st) in [(100, 100), (200, 100), (200, 200), (200, 400), (400, 800)] {
        let sol = solve(&beam, &load_c, &cfg(iv, st)).unwrap();
        let wbar = sol.tip_vertical().into_base() / l;
        let xbar = sol.tip_horizontal().into_base() / l;
        println!(
            "C iv={iv} steps={st}: w/L={wbar:.10} (err {:.3e}) x/L={xbar:.10} (err {:.3e}) slope={:.10}",
            wbar - 0.6062054688272289,
            xbar - 0.7093495436103215,
            sol.tip_slope().into_base()
        );
    }
    // Case D1/D3 tapered. References: D1 w=1.344932449821378e-3, D3 w=4.7676018338192235e-3.
    let d1 = tapered(Taper::Linear { tip_ratio: 0.5 }, Taper::Uniform);
    let load_d = BeamLoad {
        drive: ElectricalDrive::VoltagePerLayer(ElectricPotential::from_base(100.0)),
        ..Default::default()
    };
    for (iv, st) in [(200, 100), (200, 400), (400, 400)] {
        let sol = solve(&d1, &load_d, &cfg(iv, st)).unwrap();
        let w = sol.tip_vertical().into_base();
        println!(
            "D1 iv={iv} steps={st}: w={w:.12e} err={:.3e}",
            w - 1.344932449821378e-3
        );
    }
    let load_d3 = BeamLoad {
        tip_force: Force::from_base(0.5),
        ..load_d
    };
    let sol = solve(&d1, &load_d3, &cfg(200, 400)).unwrap();
    println!(
        "D3: w={:.12e} err={:.3e}",
        sol.tip_vertical().into_base(),
        sol.tip_vertical().into_base() - 4.7676018338192235e-3
    );
    let pbl = blocked_force(&d1, &load_d, &cfg(200, 200)).unwrap();
    println!(
        "D1 blocked force: {:.10} (ref -0.19591306441593595)",
        pbl.into_base()
    );
    let pcr = critical_axial_load(&beam, &cfg(200, 100)).unwrap();
    println!(
        "Leo buckling: {:.10} (ref 6.684689094832542)",
        pcr.into_base()
    );
    let d2 = tapered(Taper::Uniform, Taper::Linear { tip_ratio: 0.5 });
    let pcr2 = critical_axial_load(&d2, &cfg(200, 100)).unwrap();
    println!(
        "Tapered buckling: {:.8} (ref 1571.9002212660278)",
        pcr2.into_base()
    );
}
