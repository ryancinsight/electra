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

Rows are eliminated in Markowitz order. A pivot must reach 0.1 of the largest magnitude left in its row. A diagonal entry that does is preferred, which keeps the fill of a passive network close to that of a minimum degree order. A row that cancels to rounding level returns `MnaError::RankDeficient`. When a third of the remaining block is filled, the rest is eliminated as a dense block with the same pivot rules. Floating nodes, source loops and dependent controlled sources are checked before the factor, and those checks catch most singular circuits. Electra then checks Kirchhoff's current law and every source voltage in physical units, as for the other solvers.

Current-law rows are divided by powers of two only, so a resistor puts exactly the same current into both of its nodes. Each solution is corrected against the assembled equations until it passes the checks and the last correction is below about 1e-12 of each unknown or no longer shrinks, with a limit of 20 corrections. Most circuits take one or two. The residual is computed in twice the working precision, and each unknown is held as the sum of two numbers. The current through a small resistance between two large potentials therefore keeps its digits. This applies to every `DirectFactor`, including one supplied by the caller.

## Accuracy

The check used 1,500 random circuits of 2 to 7 nodes above ground with resistors from 10 µΩ to 100 MΩ, independent and controlled sources, and default tolerances. The references are exact rational solutions. The parser rejected 278 circuits. Of the other 1,222, 1,125 have a unique solution and 97 are singular.

| Solver | Solvable circuits solved | Singular circuits accepted | Largest relative error |
|---|---|---|---|
| Sparse direct, before these corrections | 1,057 of 1,125 | 0 | 5.3e-7 |
| Sparse direct | 1,125 of 1,125 | 0 | 8e-11 |
| GMRES (`--solver mna`) | 874 of 1,125 | 0 | 2.5e-6 |
| Reduced, circuits without controlled sources | 500 of 608 | 0 | 6e-4 |

Three more sets of the same kind gave a largest error of 1.1e-8, and 4 of their 3,409 solvable circuits were rejected by the rank check described below. The remaining error comes from rounding each conductance, which very high gains can amplify.

Tests repeat four of these circuits against their exact solutions.

Elapsed CLI times on a two-core Linux machine:

| Circuit | Reduced | GMRES | Sparse direct |
|---|---|---|---|
| Grid, 2,500 nodes | fails after 6.2 s | stagnates after 1.6 s | 0.05 s |
| Grid, 22,500 nodes | fails after 60 s | over 60 s | 0.54 s |
| Grid, 90,000 nodes | over 60 s | over 60 s | 5.6 s |
| Chain, 100,000 nodes | 54.6 s | stagnates | 0.53 s |

## Cost

Both factors, the assembled matrix and the lists of the elimination each occupy one allocation, with 12-byte entries and 32-bit indices. The rows under elimination keep their own storage, because they grow. The unknowns of the factors are numbered in elimination order, so each solution crosses memory almost in sequence. A counting allocator and the minimum of five to nine runs on a two-core x86-64 Linux machine gave the following for `operating_point_direct`.

| Circuit | Unknowns | Peak heap | Allocations | Time |
|---|---:|---:|---:|---:|
| Rail of 16,000 segments with a load at each tap | 16,002 | 3.7 MB | 18,970 | 7 ms |
| Mesh of 128 × 128 nodes, 1 kΩ from each to ground | 16,385 | 26.0 MB | 82,241 | 183 ms |
| Random links, 4 per node, 4,000 nodes, 1 kΩ from each to ground | 4,001 | 95.9 MB | 22,622 | 597 ms |

A sweep point allocates nothing. A sweep of 101 points takes 341 ms after its preparation on the mesh.

## Limits

- The factor holds one operating point topology. A sweep reuses it.
- Networks without a sparse ordering fill in, and their time grows with the cube of the block that remains. Such a network converges fast in the reduced solver when every node has a load to ground. If the default is slow there, try `--solver reduced`, which has a looser accuracy. Direct times for three-dimensional and random networks with 1 kΩ from every node to ground:

  | Circuit | Sparse direct |
  |---|---|
  | Cube, 24 × 24 × 24 nodes | 2.8 s |
  | Random links, 4 per node, 4,000 nodes | 0.9 s |
  | Random links, 4 per node, 8,000 nodes | 6.9 s |

  The reduced solver takes 0.05 s on the 4,000-node random network.
- The printed node voltage is rounded to one number. Take a branch current from the reported currents and not from the difference of two printed voltages.

## Rank check of controlled sources

A circuit with controlled sources is tested for independent equations before any solver runs. The test factors the matrix with the same Markowitz elimination, which `SparseLu` then also uses for the solution, and estimates how far a rounding error in the coefficients can move the solution. It returns `MnaError::RankDeficient` when an error of rounding size could make the equations dependent. The units of the rows and columns hardly affect the result. The test does not become stricter only because a circuit has more nodes. It can still reject a solvable circuit in which a coefficient change of rounding size matters, such as a 1 mΩ link with a leak of 100 GΩ, or a long chain of stages with very high gain. The norm estimate is a lower bound of the true norm.
