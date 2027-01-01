//! Check actual KiCad discs and routing masks after a change of origin.
use electra_board::{
    board::Board,
    geom::{GridSpec, Nm, Point, mechanical_features},
    kicad::export::write_kicad_pcb,
    pipeline::block_mechanical,
    route::{Grid, NodeId},
    rules::DesignRules,
};

fn spec(side: Nm) -> GridSpec {
    GridSpec::cover(side, side, Nm(side.0 / 10), 2).unwrap()
}

#[test]
fn automatic_layout_fits_as_a_complete_set_at_export_precision() {
    for (side, expected) in [
        (4_000_000, 0),
        (5_000_000, 0),
        (9_890_000, 0),
        (9_899_500, 0), // 1 nm clearance lost at 1 µm export resolution
        (10_000_000, 7),
        (50_000_000, 7),
        (200_000_000, 7),
    ] {
        let side = Nm(side);
        let mut grid = spec(side);
        grid.origin = Point::new(Nm(650), Nm(650));
        let pcb = write_kicad_pcb(&Board::new(grid), &[], &[], &DesignRules::default());
        let mut discs = Vec::<(f64, f64, f64)>::new();
        for line in pcb.lines().filter(|l| l.contains("(footprint ")) {
            let radius = if line.contains(":MountingHole") {
                1.6
            } else {
                assert!(line.contains(":FIDUCIAL"));
                0.5
            };
            let xy = line
                .split_once("(at ")
                .unwrap()
                .1
                .split(')')
                .next()
                .unwrap();
            let (x, y) = xy.split_once(' ').unwrap();
            let x = x.parse::<f64>().unwrap() - grid.origin.x.to_mm();
            let y = y.parse::<f64>().unwrap() - grid.origin.y.to_mm();
            assert!(
                x.min(y) > radius && x.max(y) + radius < side.to_mm(),
                "{line}"
            );
            for &(a, b, r) in &discs {
                assert!((x - a).hypot(y - b) > r + radius, "{line}");
            }
            discs.push((x, y, radius));
        }
        assert_eq!(discs.len(), expected);
        assert_eq!(mechanical_features(side, side).len(), expected);
    }
}

#[test]
fn mechanical_masks_follow_the_grid_origin() {
    let a = spec(Nm::from_mm(50.));
    let b = GridSpec {
        origin: Point::new(Nm::from_mm(-100.), Nm::from_mm(85.)),
        ..a
    };
    let mask = |s: GridSpec| {
        let mut grid = Grid::new(s);
        block_mechanical(&mut grid, s);
        (0..s.len())
            .map(|i| grid.is_blocked(NodeId(i)))
            .collect::<Vec<_>>()
    };
    let base = mask(a);
    assert!(base[a.node_index(1, 1, 0)] && base[a.node_index(1, 1, 1)]);
    assert!(!base[a.node_index(5, 5, 0)]);
    assert_eq!(base, mask(b));
}
