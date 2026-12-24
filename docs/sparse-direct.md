# Sparse direct DC analysis

`electra op FILE --solver direct` and `electra dc FILE --solver direct` factor the modified nodal equations once with the first-party `direct::SparseLu`. In Rust, call `operating_point_direct::<SparseLu>` or `dc_sweep_direct::<SparseLu>`.

## When to use it

Use it when a circuit has long resistive paths or more than a few hundred nodes. The conditioning of a rail grows with the square of its length, and both iterative solvers stall on it. The rail below has 0.0048 ohm segments and a 24.7 mA draw at every tap, fed through the resistance shown. Tolerances are the defaults.

| Rails x taps | Feed (ohm) | Reduced solver | GMRES | Sparse direct |
|---|---|---|---|---|
| 1 x 24 | 1 | no convergence | stagnates | solves |
| 48 x 24 | 0.008 | solves | stagnates | solves |
| 1 x 200 | 1 | no convergence | stagnates | solves |

## Method

Rows are eliminated in Markowitz order. A pivot must reach 0.1 of the largest magnitude left in its row. A diagonal entry that does is preferred, which keeps the fill of a passive network close to that of a minimum degree order. A row that cancels to rounding level returns `MnaError::RankDeficient`. Floating nodes, source loops and dependent controlled sources are checked before the factor, and those checks catch most singular circuits. Each solution gets two refinement passes against the assembled coefficients. Electra then checks Kirchhoff's current law and every source voltage in physical units, as for the other solvers.

## Cost

The factors, the matrix and the lists of the elimination each occupy one allocation with 12-byte entries and 32-bit indices. The rows under elimination keep their own storage, because they grow. After the factorization the matrix is stored in elimination order, so each solution crosses memory almost in sequence. The following is a counting-allocator measurement of `operating_point_direct` on x86-64.

| Circuit | Unknowns | Peak heap | Allocations |
|---|---:|---:|---:|
| Rail of 16,000 segments with a load at each tap | 16,002 | 4.2 MB | 18,971 |
| Mesh of 128 x 128 nodes with a leak at each node | 16,385 | 23.9 MB | 92,714 |

A sweep point allocates nothing.

## Limits

- The factor holds one operating point topology. A sweep reuses it.
- Networks without a sparse ordering, such as dense coupling, fill in and lose the advantage.
- A node voltage `V` rounds to about `V * 2.2e-16`. Through a resistance `R` this is a current of `V * 2.2e-16 / R`, and no solver can balance the node below it. Raise `--atol-amps` when very small resistances meet large voltages.

## Rank check of controlled sources

A circuit with controlled sources is tested for independent equations before any solver runs. The test factors the matrix with the same Markowitz elimination, which `SparseLu` then also uses for the solution, and estimates how far a rounding error in the coefficients can move the solution. It returns `MnaError::RankDeficient` when an error of rounding size could make the equations dependent. The units of the rows and columns hardly affect the result. The test does not become stricter only because a circuit has more nodes. It can still reject a solvable circuit in which a coefficient change of rounding size matters, such as a 1 mΩ link with a leak of 100 GΩ, or a long chain of stages with very high gain. The norm estimate is a lower bound of the true norm.
