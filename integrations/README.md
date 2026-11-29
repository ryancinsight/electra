# Consumer integration previews

The two patches replace existing production-path code with calls to Electra. They were tested in isolated checkouts of the commits below using a local override for the unpublished `electra-network 0.1.0` package. They are candidates for the downstream repositories. Neither consumer has been switched on its default branch.

| Consumer and baseline | Change | Local evidence, macOS arm64 · Rust 1.97.0 |
| --- | --- | --- |
| [CFDrs 40021147](https://github.com/ryancinsight/CFDrs/commit/40021147e365520bd0e763f258638540f19ba1ff) | [cfdrs.patch](cfdrs.patch) passes Aequitas pressure and hydraulic conductance to the branch stamp, emitting conductance and volumetric flow at the COO/RHS storage boundary. Boundary classification, pressure/flow types and solver selection remain in CFDrs. | **523/523** `cfd-1d` library tests passed. Four matrix-assembly tests cover the hand-computed Laplacian, identity rows, symmetric active block and Neumann source. |
| [kwavers 7d6c4b89](https://github.com/ryancinsight/kwavers/commit/7d6c4b89d5acbe223391d08abba2ec144382c7bb) | [kwavers-driver.patch](kwavers-driver.patch) delegates each fixed-budget IR-drop iteration to the sweep over typed Aequitas voltages, currents and conductances using borrowed CSR runs. It preserves the existing row and neighbour summation order. | **495/495** `kwavers-driver` library tests passed. The 100-segment, 40,000-sweep fixture retained the required `f64` bits `4591621414013336774`. |


## Checking the release archives

Use Cargo 1.97.0 to package the reviewed workspace with
`cargo +1.97.0 package --workspace --locked --offline`. Retain the six
`.crate` files together outside Cargo's package output directory. From a
clean checkout of the same full commit, run
`python scripts/verify-release-packages.py <commit> <retained-directory>`
with the same checkout line endings and Cargo configuration.

The verifier rebuilds the workspace packages and compares the complete
compressed bytes using SHA-256. It checks each archive's Git commit and path,
checks registry checksums against the reviewed workspace lockfile, and ties
each packaged Electra dependency to its sibling archive's digest. At
`707e6a9047d451f5fdfc8c341e8f2bd6fdc0ac05` all six archives reproduced.
Changing one byte of the board archive caused rejection. A final release
candidate needs its own archive comparison and both downstream install receipts.

## Reproduce

Apply each patch in a clean checkout of its corresponding baseline. Set `ELECTRA_ROOT` to the absolute path of this Electra checkout. Run the applicable pair of commands in that consumer repository:

```sh
# CFDrs
git apply "$ELECTRA_ROOT/integrations/cfdrs.patch"
cargo +1.97.0 --config "patch.crates-io.electra-network.path='${ELECTRA_ROOT}/crates/electra-network'" test -p cfd-1d --lib

# kwavers
git apply "$ELECTRA_ROOT/integrations/kwavers-driver.patch"
cargo +1.97.0 --config "patch.crates-io.electra-network.path='${ELECTRA_ROOT}/crates/electra-network'" test -p kwavers-driver --lib
```

Add `--offline` after `test` when the consumers’ pre-existing dependency graphs are cached. The local override enables qualification before publication. On adoption, resolve the actual Atlas release, regenerate the consumer lockfile, rerun the complete repository gates and remove the corresponding preview from Electra once the downstream change is linked.
