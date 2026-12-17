# Changelog

## electra-board 0.10.0

Breaking. Integer nanometre coordinates stay `Nm(i64)`, and the exact `i128`
orientation predicates are unchanged. Float distances and pair margins are
`NmF64` instead of a raw nanometre `f64`. `Nm::length` and `NmF64::length`
are the only conversions into an aequitas `Length`, through the nanometre
unit. Millimetre and micrometre constructors use those unit scales.

Downstream: `kwavers-driver` (and any other consumer of `electra-board` 0.9)
must adopt 0.10 before it can call `euclid`, `dist_point_seg`, `dist_seg_seg`,
`distance_to_polygon_boundary`, or `PairMargins` and treat the result as `f64`.

## electra-ac 0.11.0

Breaking. `DelayedReciprocalModel::new` takes `EvenModeGain` and `OddModeGain`.
Both wrap `Dimensionless`, and they are different types, so the modes cannot
be swapped by argument position.

Cyclic frequency becomes angular frequency through
`AngularFrequency::from_frequency`. The nodal, ladder, PDN, line, and
coupled-winding kernels share that factor. Subnormal `ωC` and `ωL` products
keep their previous factor ordering.

Downstream: callers of `DelayedReciprocalModel::new` pass the two mode
newtypes. `electra-circuit` and `electra-board-field` in this workspace
already require 0.11.0.

## electra-metis-probe 0.10.0

Unpublished. Facet coordinates are `Millimetre` values read once from the
millimetre file; preview extents are aequitas `Length`. Pin-list width and
row height are `ListWidthPx` and `RowHeightPx`. Screen pixels stay discrete.

## Provider

The workspace resolves a single aequitas 0.12.0. `KinematicViscosity` is no
longer an alias of `ThermalDiffusivity` in that release; this workspace does
not use either name. `Position` cannot be scaled by a bare number; this
workspace does not use `Position`.

Aequitas 0.12 has no named electrical resistivity or thermal resistance.
`electra-board-field` keeps those two names as the existing dimension
products (Ω·m and K/W).
