# Consumer integration

The original Electra 0.1.0 fixtures replace hydraulic and electrical assembly code with the shared network operations. The table pairs their recorded test results with reachable consumer revisions whose input files match each patch. The electrical baseline uses the matching manifest and IR-drop blobs because the originally recorded commit is unavailable.

| Consumer and baseline | Change | Originally reported on macOS arm64 with Rust 1.97.0 |
| --- | --- | --- |
| [CFDrs 40021147](https://github.com/ryancinsight/CFDrs/commit/40021147e365520bd0e763f258638540f19ba1ff) | [cfdrs.patch](https://github.com/ryancinsight/electra/blob/eece319d215d1583ecbb84549db6110658eaf496/integrations/cfdrs.patch) passes scalar conductance and prescribed pressures to the branch stamp for the four fixed/free endpoint cases. Callbacks append matrix triplets and accumulate the right-hand side. | **523/523** `cfd-1d` library tests passed. Four matrix-assembly tests cover the hand-computed Laplacian, identity rows, symmetric active block and Neumann source. |
| [kwavers f02b793c](https://github.com/ryancinsight/kwavers/commit/f02b793c3c57f247cf4c4d55e366838fa2440759) | [kwavers-driver.patch](https://github.com/ryancinsight/electra/blob/eece319d215d1583ecbb84549db6110658eaf496/integrations/kwavers-driver.patch) delegates each fixed-budget IR-drop iteration to a sweep over scalar node voltages. Each row borrows its neighbours from compressed sparse row storage in the original summation order. | **495/495** `kwavers-driver` library tests passed. The 100-segment, 40,000-sweep fixture retained the required `f64` bits `4591621414013336774`. |

## Source-pinned consumers

The hydraulic matrix and board analysis consumers both resolve Electra 0.9.4 at
`b17666d830a6e36337ff692e75d5f791e130ac29` in their standalone locks. CFDrs uses `electra-network`.
Kwavers uses `electra-network` and `electra-board`. Atlas pins this Electra
revision and the two tested consumer defaults. [Atlas #872](https://github.com/ryancinsight/atlas/pull/872)

| Consumer | Landed commit | Gate receipts |
| --- | --- | --- |
| [CFDrs #607](https://github.com/ryancinsight/CFDrs/pull/607) | `3ebcf62c133b886c7a1b49afa5919ee7c9654b4c` | [Rust and SemVer](https://github.com/ryancinsight/CFDrs/actions/runs/46595124615) · [Python wheels](https://github.com/ryancinsight/CFDrs/actions/runs/46595167515) |
| [Kwavers #1205](https://github.com/ryancinsight/kwavers/pull/1205) | `08c3c0170ad81e1f02ac5b2dbd7176464015c3b1` | [Rust](https://github.com/ryancinsight/kwavers/actions/runs/46594490318) · [k-Wave and wheel](https://github.com/ryancinsight/kwavers/actions/runs/46594489708) |

## Released consumer blockers

The v1.0 release check requires both consumer artifacts to install from their
release channels and pass the integration fixtures against the reviewed
Electra candidate. The 0.9.7 work confirmed 523 CFDrs and 498 all-feature Kwavers
driver tests against candidate source. Those were local consumer replays.
[Electra 0.9.7 qualification](https://github.com/ryancinsight/electra/pull/121)

| Consumer | Released artifact checked December 3, 2026 | Evidence needed |
| --- | --- | --- |
| CFDrs | The CFDrs Python 0.3.0 release predates its Electra dependency. The public registry has no `cfd-1d` package. CFDrs merged internal path/version declarations and the 0.9.5 Electra source pin. | Publish an artifact with the Electra-backed hydraulic path. Install with a clean dependency lock, verify the Electra artifact digest and replay the matrix/solver fixtures. [CFDrs Python 0.3.0](https://github.com/ryancinsight/CFDrs/releases/tag/cfdrs-python-v0.3.0) · [Internal version declarations](https://github.com/ryancinsight/CFDrs/pull/612) · [Electra pin](https://github.com/ryancinsight/CFDrs/pull/613) |
| Kwavers Driver | The latest published driver is 0.5.0, which predates the Electra dependency. The 0.5.1 source uses the Electra 0.9.5 source pin. Its independent release SemVer check rejected the 0.5.1 API against 0.5.0. | Resolve the driver’s SemVer release gate, publish the Electra-backed driver and replay IR drop and board checks from a clean installation with the candidate digest. [Kwavers Driver 0.5.0](https://crates.io/crates/kwavers-driver/0.5.0) · [Source integration](https://github.com/ryancinsight/kwavers/pull/1213) · [Driver release SemVer](https://github.com/ryancinsight/kwavers/actions/runs/46678196744) |

## Checking a released consumer

The [CFDrs registry migration](https://github.com/ryancinsight/CFDrs/pull/614)
landed on December 3. Its [release plan](https://github.com/ryancinsight/CFDrs/actions/runs/47208924577)
verified the graph and reports that the new CFDrs crate names need a token for
their first publication. The [Kwavers Driver 0.6 release change](https://github.com/ryancinsight/kwavers/pull/1214)
selects the published Electra provider checksums and gives the existing API
changes a breaking 0.x version.

Run the consumer qualification fixture from a fresh standalone workspace and
Cargo home. Fetch the locked registry dependencies, then verify the resolved
consumer and its direct Electra dependencies before running the fixture.
Supply the registry archives, the exact Electra candidate version, and the
reviewed Git commit. The verifier checks the archive digests against the actual
Cargo lock, follows the resolved consumer's dependency edges, and checks the
Electra archives' commit and repository paths. Save its output with the
fixture results and Cargo lock.

~~~sh
python3 scripts/verify-consumer-packages.py \
  kwavers-driver /absolute/qualification/Cargo.toml \
  ELECTRA_VERSION ELECTRA_GIT_SHA /absolute/registry-archives
~~~

Select `cfd-1d` for the hydraulic fixture. The verifier expects
`electra-network` for both consumers and `electra-board` for Kwavers Driver.
The consumer artifact and each required Electra archive must be present.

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

At the registered 0.9.4 source, all six archives reproduced and the frozen
beta API check passed. An offline Windows install of the circuit archive
used Cargo 1.97.0 and verified all 15 dependency archive checksums against
the packaged lock. The installed CLI returned 6 V at the divider output,
3 mA through both resistors, and −3 mA at the ideal source. These values
follow from a 9 V source across 1 kΩ and 2 kΩ series resistors.
[Exact package archives](https://github.com/ryancinsight/electra/actions/runs/46592731186) ·
[Install evidence](https://github.com/ryancinsight/atlas/pull/872) ·
[Windows, macOS, and Linux replay](https://github.com/ryancinsight/electra/actions/runs/46587539617)

## Replay the consumer integrations

Fetch the landed commit listed above from its consumer repository and check it out in a clean worktree. Run the command from that repository root with its committed dependency lock.

~~~sh
# CFDrs
cargo +1.97.0 nextest run --locked -p cfd-1d --lib

# Kwavers
cargo +1.97.0 nextest run --locked -p kwavers-driver --lib
~~~

For the original 0.1.0 fixture, the patches linked in the table belong to Electra revision `eece319d215d1583ecbb84549db6110658eaf496`. At each listed consumer baseline, pass the corresponding original patch to `git apply --check` before applying it. Each original patch passed this check on the listed baseline. Current Electra and consumer development use the source-pinned changes above.
