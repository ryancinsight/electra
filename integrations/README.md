# Consumer integration

The original Electra 0.1.0 fixtures replace hydraulic and electrical assembly code with the shared network operations. The table pairs their recorded test results with reachable consumer revisions whose input files match each patch. The electrical baseline uses the matching manifest and IR-drop blobs because the originally recorded commit is unavailable.

| Consumer and baseline | Change | Originally reported on macOS arm64 with Rust 1.97.0 |
| --- | --- | --- |
| [CFDrs 40021147](https://github.com/ryancinsight/CFDrs/commit/40021147e365520bd0e763f258638540f19ba1ff) | [cfdrs.patch](https://github.com/ryancinsight/electra/blob/eece319d215d1583ecbb84549db6110658eaf496/integrations/cfdrs.patch) passes scalar conductance and prescribed pressures to the branch stamp for the four fixed/free endpoint cases. Callbacks append matrix triplets and accumulate the right-hand side. | **523/523** `cfd-1d` library tests passed. Four matrix-assembly tests cover the hand-computed Laplacian, identity rows, symmetric active block and Neumann source. |
| [kwavers f02b793c](https://github.com/ryancinsight/kwavers/commit/f02b793c3c57f247cf4c4d55e366838fa2440759) | [kwavers-driver.patch](https://github.com/ryancinsight/electra/blob/eece319d215d1583ecbb84549db6110658eaf496/integrations/kwavers-driver.patch) delegates each fixed-budget IR-drop iteration to a sweep over scalar node voltages. Each row borrows its neighbours from compressed sparse row storage in the original summation order. | **495/495** `kwavers-driver` library tests passed. The 100-segment, 40,000-sweep fixture retained the required `f64` bits `4591621414013336774`. |

## Source-pinned consumers

The hydraulic matrix and electrical IR-drop integration candidates both require Electra 0.9.0 at revision `19ace5b7001efcba9b2b6aa8584023a82ad96c96`. Both use `electra-network`. The electrical consumer also pins `electra-board`. All three hosted Rust test shards passed on the hydraulic candidate at `438f3c6`. The electrical candidate at `1bae2ee` still reports eight conformance classes above the committed limits. The adoption check requires both changes on their default branches with clean lockfiles. The release check additionally requires installation and validation of both released consumers. [Hydraulic candidate](https://github.com/ryancinsight/CFDrs/pull/597) · [Hydraulic test run](https://github.com/ryancinsight/CFDrs/actions/runs/46223354372) · [Electrical candidate](https://github.com/ryancinsight/kwavers/pull/1191)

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
Changing one byte of the board archive caused rejection. All six three-board candidate archives also reproduced. An offline installation of the circuit CLI from those archives returned 6 V and 3 mA on the packaged divider. [Candidate budgets and package results](../docs/resource-budgets.md#three-board-candidate)

## Reproduce the integration candidates

Fetch the named pull head from its consumer repository, check out the full candidate revision in a clean worktree and run the corresponding command. Cargo uses that consumer's committed dependency lock.

~~~sh
# CFDrs at 438f3c6bd00d6326e9e20d8fc244abf005cc1965 (pull/597/head)
cargo +1.97.0 nextest run --locked -p cfd-1d --lib

# kwavers at 1bae2ee7705588fcb1439cfbae405dfc9dc4f53b (pull/1191/head)
cargo +1.97.0 nextest run --locked -p kwavers-driver --lib
~~~

For the original 0.1.0 fixture, the patches linked in the table belong to Electra revision `eece319d215d1583ecbb84549db6110658eaf496`. At each listed consumer baseline, pass the corresponding original patch to `git apply --check` before applying it. Each original patch passed this check on the listed baseline. Current Electra and consumer development use the source-pinned changes above.
