# Sparse direct DC analysis

`electra op FILE` and `electra dc FILE` factor the modified nodal equations once with the first-party `direct::SparseLu`. This is the default solver of the CLI, and `--solver direct` selects it by name. In Rust, call `operating_point_direct::<SparseLu>` or `dc_sweep_direct::<SparseLu>`.

## Comparison with the iterative solvers

The conditioning of a rail grows with the square of its length, and both iterative solvers stall on it. The rail below has 0.0048 ohm segments and a 24.7 mA draw at every tap, fed through the resistance shown. Tolerances are the defaults.

| Rails x taps | Feed (ohm) | Reduced solver | GMRES | Sparse direct |
|---|---|---|---|---|
| 1 x 24 | 1 | no convergence | stagnates | solves |
| 48 x 24 | 0.008 | solves | stagnates | solves |
| 1 x 200 | 1 | no convergence | stagnates | solves |

## Method

Rows are eliminated in Markowitz order. A pivot must reach 0.1 of the largest magnitude left in its row. A diagonal entry that does is preferred, which keeps the fill of a passive network close to that of a minimum degree order. A row that cancels to rounding level returns `MnaError::RankDeficient`. Floating nodes, source loops and dependent controlled sources are checked before the factor, and those checks catch most singular circuits. Electra then checks Kirchhoff's current law and every source voltage in physical units, as for the other solvers.

Each solution is corrected against the assembled equations, up to five times, until it passes these checks. The residual is computed in twice the working precision, and each unknown is held as the sum of two numbers. The current through a small resistance between two large potentials therefore keeps its digits. This applies to every `DirectFactor`, including one supplied by the caller.

## Accuracy

The check used 1,500 random circuits of 2 to 7 nodes above ground with resistors from 10 µΩ to 100 MΩ, independent and controlled sources, and default tolerances. The references are exact rational solutions. The parser rejected 278 circuits. Of the other 1,222, 1,125 have a unique solution and 97 are singular.

| Solver | Solvable circuits solved | Singular circuits accepted | Largest relative error |
|---|---|---|---|
| Sparse direct, before the extended residual | 1,057 of 1,125 | 0 | 5.3e-7 |
| Sparse direct | 1,125 of 1,125 | 0 | 5.5e-10 |
| GMRES (`--solver mna`) | 882 of 1,125 | 0 | 1.4e-6 |
| Reduced, circuits without controlled sources | 500 of 608 | 0 | 6e-4 |

A test repeats four of these circuits against their exact solutions.

Elapsed CLI times on a two-core Linux machine:

| Circuit | Reduced | GMRES | Sparse direct |
|---|---|---|---|
| Grid, 2,500 nodes | fails after 6.2 s | stagnates after 1.6 s | 0.034 s |
| Grid, 22,500 nodes | fails after 60 s | over 60 s | 1.2 s |
| Grid, 90,000 nodes | over 60 s | over 60 s | 9.6 s |
| Chain, 100,000 nodes | 54.6 s | stagnates | 0.82 s |

## Limits

- The factor holds one operating point topology. A sweep reuses it.
- Networks without a sparse ordering, such as dense coupling, fill in and lose the advantage.
- The printed node voltage is rounded to one number. Take a branch current from the reported currents and not from the difference of two printed voltages.

## Rank check of controlled sources

A circuit with controlled sources is tested for independent equations before any solver runs. The test factors the matrix with the same Markowitz elimination, which `SparseLu` then also uses for the solution, and estimates how far a rounding error in the coefficients can move the solution. It returns `MnaError::RankDeficient` when an error of rounding size could make the equations dependent. The units of the rows and columns hardly affect the result. The test does not become stricter only because a circuit has more nodes. It can still reject a solvable circuit in which a coefficient change of rounding size matters, such as a 1 mΩ link with a leak of 100 GΩ, or a long chain of stages with very high gain. The norm estimate is a lower bound of the true norm.
