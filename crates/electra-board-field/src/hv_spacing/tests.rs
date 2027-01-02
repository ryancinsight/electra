use super::*;
use aequitas::systems::si::units::Volt;

fn v(x: f64) -> ElectricPotential {
    ElectricPotential::from_unit::<Volt>(x)
}
fn m(x: Length) -> f64 {
    x.in_unit::<Millimeter>()
}
fn p(x: f64, y: f64) -> Point {
    Point::new(Nm::from_mm(x), Nm::from_mm(y))
}

#[test]
fn ipc2221b_table_6_1_all_columns() {
    use Ipc2221Column::*;
    // 50 V row (31–50 V)
    let row50 = [
        (B1, 0.10),
        (B2, 0.60),
        (B3, 0.60),
        (B4, 0.13),
        (A5, 0.13),
        (A6, 0.40),
        (A7, 0.13),
    ];
    for (c, want) in row50 {
        assert!(
            (m(ipc2221b_min_spacing(c, v(50.0))) - want).abs() < 1e-12,
            "{c:?}"
        );
    }
    // 100 V: B3 rises to 1.5 mm, A6 to 0.5 mm
    assert!((m(ipc2221b_min_spacing(B3, v(100.0))) - 1.5).abs() < 1e-12);
    assert!((m(ipc2221b_min_spacing(A6, v(100.0))) - 0.5).abs() < 1e-12);
    // 300 V: B3 12.5, A7 0.8
    assert!((m(ipc2221b_min_spacing(B3, v(300.0))) - 12.5).abs() < 1e-12);
    assert!((m(ipc2221b_min_spacing(A7, v(300.0))) - 0.8).abs() < 1e-12);
    // 20 V: A6 0.25
    assert!((m(ipc2221b_min_spacing(A6, v(20.0))) - 0.25).abs() < 1e-12);
    // 500 V row
    assert!((m(ipc2221b_min_spacing(B2, v(500.0))) - 2.5).abs() < 1e-12);
    // Above 500 V: 600 V internal = 0.25 + 100 × 0.0025 = 0.5 mm; B2 = 3.0 mm
    assert!((m(ipc2221b_min_spacing(B1, v(600.0))) - 0.5).abs() < 1e-12);
    assert!((m(ipc2221b_min_spacing(B2, v(600.0))) - 3.0).abs() < 1e-12);
    assert!((m(ipc2221b_min_spacing(B4, v(1000.0))) - (0.8 + 500.0 * 0.00305)).abs() < 1e-12);
    // Legacy B2 helper agrees with column B2.
    for x in [10.0, 40.0, 160.0, 400.0, 700.0] {
        assert_eq!(
            ipc2221b_min_spacing(B2, v(x)),
            crate::dielectric::ipc2221_min_spacing(v(x))
        );
    }
}

#[test]
fn iec60664_clearance_table_f2() {
    use FieldCondition::*;
    use InsulationGrade::Basic;
    use PollutionDegreeKind::*;
    let c = |kv: f64, pd, f| m(Iec60664::clearance(v(kv * 1000.0), pd, f, Basic).unwrap());
    assert!((c(2.5, Pd2, Inhomogeneous) - 1.5).abs() < 1e-12);
    assert!((c(2.5, Pd1, Homogeneous) - 0.45).abs() < 1e-12);
    assert!((c(4.0, Pd3, Inhomogeneous) - 3.0).abs() < 1e-12);
    assert!((c(0.33, Pd1, Inhomogeneous) - 0.01).abs() < 1e-12);
    assert!((c(1.5, Pd3, Inhomogeneous) - 0.8).abs() < 1e-12);
    // Next higher row: 2.2 kV uses the 2.5 kV row.
    assert!((c(2.2, Pd2, Inhomogeneous) - 1.5).abs() < 1e-12);
    // Reinforced: 2.5 kV basic → next preferred 4.0 kV → 3.0 mm
    let r =
        Iec60664::clearance(v(2500.0), Pd2, Inhomogeneous, InsulationGrade::Reinforced).unwrap();
    assert!((m(r) - 3.0).abs() < 1e-12);
    assert!(Iec60664::clearance(v(60_000.0), Pd2, Inhomogeneous, Basic).is_none());
}

#[test]
fn iec60664_altitude_table_a2() {
    let f = |h: f64| Iec60664::altitude_factor(Length::from_base(h)).unwrap();
    assert_eq!(f(1000.0), 1.0);
    assert!((f(2000.0) - 1.00).abs() < 1e-12);
    assert!((f(5000.0) - 1.48).abs() < 1e-12);
    assert!((f(4500.0) - (1.29 + 0.5 * (1.48 - 1.29))).abs() < 1e-12);
    assert!(Iec60664::altitude_factor(Length::from_base(21000.0)).is_none());
}

#[test]
fn iec60664_creepage_table_f4() {
    use CreepageSurface::*;
    use InsulationGrade::Basic;
    use MaterialGroupKind::*;
    use PollutionDegreeKind::*;
    let c = |volt, pd, g, s| m(Iec60664::creepage(v(volt), pd, g, s, Basic).unwrap());
    // GOBA: 400 V PD2 group I → 2.0 mm, group III → 4.0 mm; PD3 group III → 6.3 mm
    assert!((c(400.0, Pd2, I, OtherMaterial) - 2.0).abs() < 1e-12);
    assert!((c(400.0, Pd2, IIIa, OtherMaterial) - 4.0).abs() < 1e-12);
    assert!((c(400.0, Pd3, IIIb, OtherMaterial) - 6.3).abs() < 1e-12);
    // PCB: 250 V PD2 (I..IIIa) → 1.0 mm; IIIb → 2.5 mm
    assert!((c(250.0, Pd2, IIIa, PrintedWiring) - 1.0).abs() < 1e-12);
    assert!((c(250.0, Pd2, IIIb, PrintedWiring) - 2.5).abs() < 1e-12);
    assert!(
        (c(230.0, Pd1, I, PrintedWiring) - (0.40 + (230.0 - 200.0) / 50.0 * 0.16)).abs() < 1e-12
    );
    // Interpolation: 300 V is between 250 and 320.
    let mid = c(300.0, Pd2, I, OtherMaterial);
    assert!(mid > 1.25 && mid < 1.60);
    // Reinforced doubles.
    let r =
        Iec60664::creepage(v(400.0), Pd2, I, OtherMaterial, InsulationGrade::Reinforced).unwrap();
    assert!((m(r) - 4.0).abs() < 1e-12);
    // Compile-time markers agree with runtime selection.
    let zst = Iec60664Creepage::<super::Pd2, GroupIiia>::new();
    assert_eq!(
        zst.creepage(v(400.0), OtherMaterial, Basic),
        Iec60664::creepage(v(400.0), Pd2, IIIa, OtherMaterial, Basic)
    );
    assert_eq!(
        MaterialGroupKind::from_cti(Dimensionless::from_base(175.0)),
        Some(IIIa)
    );
    assert_eq!(
        MaterialGroupKind::from_cti(Dimensionless::from_base(600.0)),
        Some(I)
    );
    assert_eq!(
        MaterialGroupKind::from_cti(Dimensionless::from_base(150.0)),
        Some(IIIb)
    );
}

#[test]
fn iec60601_tables_12_15_16() {
    use PollutionDegreeKind::*;
    // Table 12: 250 V r.m.s.: 1 MOPP 4.0 / 2.5 mm, 2 MOPP 8.0 / 5.0 mm
    let s = Iec60601::mopp_spacing(v(250.0), v(0.0), false).unwrap();
    assert!((m(s.creepage) - 4.0).abs() < 1e-12 && (m(s.clearance) - 2.5).abs() < 1e-12);
    let s = Iec60601::mopp_spacing(v(250.0), v(0.0), true).unwrap();
    assert!((m(s.creepage) - 8.0).abs() < 1e-12 && (m(s.clearance) - 5.0).abs() < 1e-12);
    // d.c. column: 354 V d.c. is the 250 V r.m.s. row; 355 V d.c. moves to the 400 V row.
    let s = Iec60601::mopp_spacing(v(0.0), v(354.0), false).unwrap();
    assert!((m(s.creepage) - 4.0).abs() < 1e-12);
    let s = Iec60601::mopp_spacing(v(0.0), v(355.0), false).unwrap();
    assert!((m(s.creepage) - 6.0).abs() < 1e-12);
    // Table 16: 250 V PD2 group IIIa → 2.5, PD2 I → 1.3; two MOOP doubles
    assert!(
        (m(Iec60601::moop_creepage(v(250.0), Pd2, MaterialGroupKind::IIIa, false).unwrap()) - 2.5)
            .abs()
            < 1e-12
    );
    assert!(
        (m(Iec60601::moop_creepage(v(250.0), Pd2, MaterialGroupKind::I, true).unwrap()) - 2.6)
            .abs()
            < 1e-12
    );
    // Table 15: 210 V peak, ≤1500 V transient, PD1/2, one MOOP → 1.0; two → 2.0
    assert!(
        (m(Iec60601::moop_secondary_clearance(
            v(210.0),
            Pd2,
            SecondaryTransient::UpTo1500V,
            false
        )
        .unwrap())
            - 1.0)
            .abs()
            < 1e-12
    );
    assert!(
        (m(
            Iec60601::moop_secondary_clearance(v(210.0), Pd2, SecondaryTransient::UpTo1500V, true)
                .unwrap()
        ) - 2.0)
            .abs()
            < 1e-12
    );
    // Typed marker
    let s = MedicalSpacing::<TwoMopp>::new()
        .spacing(
            v(250.0),
            v(354.0),
            Pd2,
            MaterialGroupKind::IIIa,
            SecondaryTransient::UpTo1500V,
        )
        .unwrap();
    assert!((m(s.clearance) - 5.0).abs() < 1e-12);
}

#[test]
fn slot_aware_creepage_exceeds_air_clearance() {
    // Pads at (0,0) and (10,0) mm separated by a vertical slot x ∈ [4,6], y ∈ [-3, 3].
    let slot = Slot {
        outline: vec![p(4.0, -3.0), p(6.0, -3.0), p(6.0, 3.0), p(4.0, 3.0)],
    };
    let a = p(0.0, 0.0);
    let b = p(10.0, 0.0);
    assert!((m(air_clearance(a, b)) - 10.0).abs() < 1e-9);
    let creep = m(surface_creepage(a, b, std::slice::from_ref(&slot), mm(1.0)));
    // Around the slot end via its near corners: (0,0)→(4,3)→(6,3)→(10,0) = 5 + 2 + 5 = 12 mm
    let want = 12.0;
    assert!((creep - want).abs() < 1e-6, "{creep} vs {want}");
    // A slot narrower than X is bridged.
    let narrow = Slot {
        outline: vec![p(4.9, -3.0), p(5.1, -3.0), p(5.1, 3.0), p(4.9, 3.0)],
    };
    assert!((m(surface_creepage(a, b, &[narrow], mm(1.0))) - 10.0).abs() < 1e-9);
    // Slot not between the points: unchanged.
    let away = Slot {
        outline: vec![p(4.0, 5.0), p(6.0, 5.0), p(6.0, 8.0), p(4.0, 8.0)],
    };
    assert!((m(surface_creepage(a, b, &[away], mm(1.0))) - 10.0).abs() < 1e-9);
    assert!((m(Iec60664::groove_width_x(PollutionDegreeKind::Pd2, mm(6.0))) - 1.0).abs() < 1e-12);
    assert!((m(Iec60664::groove_width_x(PollutionDegreeKind::Pd2, mm(1.5))) - 0.5).abs() < 1e-12);
}

#[test]
fn stand_in_units() {
    assert!((Length::from_unit::<Mil>(10.0_f64).in_unit::<Mil>() - 10.0).abs() < 1e-12);
    assert!((Length::from_unit::<Mil>(1.0_f64).in_unit::<Millimeter>() - 0.0254).abs() < 1e-15);
    assert!(
        (aequitas::systems::si::quantities::ElectricFieldStrength::from_unit::<VoltPerMillimeter>(
            3.0_f64
        )
        .in_unit::<VoltPerMillimeter>()
            - 3.0)
            .abs()
            < 1e-12
    );
}
