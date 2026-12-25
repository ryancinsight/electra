# Sparse direct DC analysis

`electra op FILE` and `electra dc FILE` factor the modified nodal equations once with the first-party `direct::SparseLu`. This is the default solver of the CLI, and `--solver direct` selects it by name. In Rust, call `operating_point_direct::<SparseLu>` or `dc_sweep_direct::<SparseLu>`.

## Comparison with the iterative solvers

The conditioning of a rail grows with the square of its length, and GMRES stalls on it. The rail below has 0.0048 ohm segments and a 24.7 mA draw at every tap, fed through the resistance shown. Tolerances are the defaults.

| Rails x taps | Feed (ohm) | Reduced solver | GMRES | Sparse direct |
|---|---|---|---|---|
| 1 x 24 | 1 | solves | stagnates | solves |
| 48 x 24 | 0.008 | solves | stagnates | solves |
| 1 x 200 | 1 | solves | stagnates | solves |

The reduced solver uses conjugate gradients. The Gauss–Seidel iteration that it replaces failed on both rails with the 1 ohm feed.

## Method

Rows are eliminated in Markowitz order. A pivot must reach 0.1 of the largest magnitude left in its row. A diagonal entry that does is preferred, which keeps the fill of a passive network close to that of a minimum degree order. A row that cancels to rounding level returns `MnaError::RankDeficient`.

Once no row with four entries or fewer is left, 200 equations or more continue in a multifrontal elimination. An approximate minimum degree order groups the nodes into small dense fronts that form a tree. A pivot below the threshold of its row moves to the parent of its front. The fronts use the same pivot rules. Branches of the tree, and the update of a large front, run on all available processors. The answer is bit for bit the same for any number of threads. A network with a hub, which is a node with more neighbours than ten times the square root of the number of equations, stays in the Markowitz elimination at its slower speed. So does one whose rows cannot be paired with pivots. That elimination turns to a dense block when a third of the rest is filled.

Floating nodes, source loops and dependent controlled sources are checked before the factor, and those checks catch most singular circuits. Electra then checks Kirchhoff's current law and every source voltage in physical units, as for the other solvers.

Current-law rows are divided by powers of two only, so a resistor puts exactly the same current into both of its nodes. Each solution is corrected against the assembled equations until it passes the checks and the last correction is below about 1e-12 of each unknown or no longer shrinks, with a limit of 20 corrections. Most circuits take one or two. The residual is computed in twice the working precision, and each unknown is held as the sum of two numbers. The current through a small resistance between two large potentials therefore keeps its digits. This applies to every `DirectFactor`, including one supplied by the caller.

## Accuracy

The check used 1,500 random circuits of 2 to 7 nodes above ground with resistors from 10 µΩ to 100 MΩ, independent and controlled sources, and default tolerances. The references are exact rational solutions. The parser rejected 278 circuits. Of the other 1,222, 1,125 have a unique solution and 97 are singular.

| Solver | Solvable circuits solved | Singular circuits accepted | Largest relative error |
|---|---|---|---|
| Sparse direct, before these corrections | 1,057 of 1,125 | 0 | 5.3e-7 |
| Sparse direct | 1,125 of 1,125 | 0 | 8e-11 |
| GMRES (`--solver mna`) | 874 of 1,125 | 0 | 2.5e-6 |
| Reduced with Gauss–Seidel, circuits without controlled sources | 500 of 608 | 0 | 6e-4 |

Three more sets of the same kind gave a largest error of 1.1e-8, and 4 of their 3,409 solvable circuits were rejected by the rank check described below. The remaining error comes from rounding each conductance, which very high gains can amplify.

A later set of 600 random passive circuits, with resistors from 10 µΩ to 100 MΩ and one or two voltage sources, compares the reduced solver before and after its change to conjugate gradients. Gauss–Seidel solved 458. The conjugate gradients solve all 600, as the direct solver does, because they keep the digits below the rounding of each node voltage. The reduced solver stops at the current tolerance, so its results are less exact: its largest voltage error is 3.4e-7 of the largest voltage, and that of the direct solver is 1.6e-10.

Tests repeat four of these circuits against their exact solutions.

Elapsed CLI times on a two-core x86-64 Linux machine, as the median of five runs, or one run for GMRES. They include reading the deck and printing every probe. The grids have 4.8 mΩ between neighbours and a 1 mA draw at every node, fed at one corner. The chain has 10 Ω segments and 10 kΩ to ground at every node.

| Circuit | Reduced | GMRES | Sparse direct |
|---|---|---|---|
| Grid, 2,500 nodes | 0.013 s | stagnates after 1.5 s | 0.012 s |
| Grid, 22,500 nodes | 0.24 s | iteration limit after 34 s | 0.12 s |
| Grid, 90,000 nodes | 1.8 s | over 60 s | 1.3 s |
| Chain, 100,000 nodes | 1.4 s | stagnates after 16 s | 0.57 s |

## Cost

The factors lie in a few flat arrays with 12 bytes for each entry. Small fronts share these arrays, and a large front gets arrays of its exact size. Parts from several threads therefore join without a copy. The rows under elimination keep their own storage, because they grow. The table compares versions 0.14.0 and 0.14.1, whose results are bit-identical. It gives the peak heap of `operating_point_direct` from a counting allocator, and the minimum time of nine runs on a two-core x86-64 Linux machine.

| Circuit | Peak heap 0.14.0 | 0.14.1 | Time 0.14.0 | 0.14.1 | 101 sweep points 0.14.0 | 0.14.1 |
|---|---:|---:|---:|---:|---:|---:|
| Mesh, 128 × 128 nodes | 28.2 MB | 18.6 MB | 61 ms | 50 ms | 412 ms | 300 ms |
| Mesh, 300 × 300 nodes | 181.2 MB | 121.4 MB | 480 ms | 390 ms | 7.8 s | 5.5 s |
| Cube, 24 × 24 × 24 nodes | 83.2 MB | 62.6 MB | 230 ms | 213 ms | 2.3 s | 1.7 s |
| Random links, 4 per node, 4,000 nodes | 94.3 MB | 85.2 MB | 375 ms | 348 ms | 2.0 s | 1.4 s |
| Rail of 16,000 segments with a load at each tap | 7.2 MB | 3.7 MB | 13 ms | 6 ms | 212 ms | 194 ms |
| 2,000 cells with every kind of source | 7.4 MB | 3.7 MB | 12 ms | 7 ms | 85 ms | 65 ms |

The meshes, the cube and the random links have 1 kΩ from every node to ground. Sweep times exclude the factorization. A sweep point allocates nothing.

## Limits

- The factor holds one operating point topology. A sweep reuses it.
- Networks without a sparse ordering fill in, and their time grows with the cube of the largest front. Such a network converges fast in the reduced solver when every node has a load to ground. If the default is slow there, try `--solver reduced`, which stops at the current tolerance. Direct times for three-dimensional and random networks with 1 kΩ from every node to ground:

  | Circuit | Sparse direct |
  |---|---|
  | Cube, 24 × 24 × 24 nodes | 0.5 s |
  | Random links, 4 per node, 4,000 nodes | 0.6 s |
  | Random links, 4 per node, 8,000 nodes | 4.5 s |

  The reduced solver takes 0.05 s on the 4,000-node random network.
- The printed node voltage is rounded to one number. Take a branch current from the reported currents and not from the difference of two printed voltages.

## Rank check of controlled sources

A circuit with controlled sources is tested for independent equations before any solver runs. The test factors the matrix with the same Markowitz elimination, which `SparseLu` then also uses for the solution, and estimates how far a rounding error in the coefficients can move the solution. It returns `MnaError::RankDeficient` when an error of rounding size could make the equations dependent. The units of the rows and columns hardly affect the result. The test does not become stricter only because a circuit has more nodes. It can still reject a solvable circuit in which a coefficient change of rounding size matters, such as a 1 mΩ link with a leak of 100 GΩ, or a long chain of stages with very high gain. The norm estimate is a lower bound of the true norm.
