# Switched linear networks

`electra_circuit::transient::LinearMode` propagates a linear network exactly between switching events. Use it when a circuit changes configuration at known instants, such as a converter phase, a clamp interval or a released node.

Each mode is `dx/dt = A x + b`, with the state `x` in SI base units (capacitor voltages in V, inductor currents in A). `over` returns the affine map of the state across a duration. `then` composes maps in time order. `periodic_state` returns the start state that a pattern reproduces, for a full period or for half a period of a half-wave symmetric drive. `square_integral` integrates the square of a linear output, which gives the energy a resistance dissipates.

## Method

The matrix exponential uses a Taylor series on a base step of norm at most 0.25 and repeated doubling. The map stores `exp(A h) - I`, so short steps keep their relative accuracy. States are balanced with powers of two, because `1/C` and `1/L` differ by many orders. Energy integrals are split at doubling times and measured from the state at each split, so a small ripple around a settled state keeps its accuracy. The periodic state is a direct solve with partial pivoting; it does not iterate over cycles.

## Piezoelectric port

`piezo_mode` builds the modes of a Butterworth–Van Dyke element with any number of motional branches, connected to a voltage source behind a resistance or left open. The element is the same `electra_ac::piezo::BvdLoad` that the AC port uses. Its motional currents are states, so the motion of each mode and the power it takes are available directly. `tests/piezo_transient.rs` checks the harmonics of a square-wave drive against the AC port and the energy of an open ring-down against the motional loss.

## Limits

- Switching instants are inputs. The mode does not detect a diode or comparator crossing.
- Every element is linear within a mode. Represent a switch by its on-resistance.
- A pattern with a conserved quantity has no unique periodic state and returns `ModeError::Singular`. A pattern whose slowest decay per period is below the rounding level returns the same error. The test uses an estimate of the rounding error, not a bound, so close to that level it can err either way, most of all when capacitances or inductances span many decades. To test a pattern that close, compose it again with each interval split into two unequal parts and compare the two periodic states. Applying the map to the result is not a test, because the map carries the rounding error that produced the state.
- Rounding is relative to the larger of the start and end states.

## Verification

`crates/electra-circuit/tests/switched_modes.rs` compares a damped ring, a square-wave RC state and an RC charge with closed forms, checks that splitting an interval changes the result by rounding only, and checks that source energy equals dissipation in a periodic series RLC.

`SeriesRc::relax` and `SeriesRl::relax` are the one-state exponential solutions. `RcDriver` uses them, so its output does not depend on how often it is observed. `advance` remains the backward Euler step for convergence studies.
