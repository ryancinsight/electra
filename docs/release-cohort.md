# Release decisions

## January 2027 · provider identity and qualification

[Issue #518](https://github.com/ryancinsight/electra/issues/518) covers the delta from published 433a473 through 5ae2724 and this sprint. On the baseline, packaged Review cannot import Ideal or call ideals, and Circuit’s packaged wire_bundle test cannot import its AC types. Rebuilding only the leaves would still resolve incompatible providers. Use the existing pinned publisher and retain the eight identities after [#513](https://github.com/ryancinsight/electra/pull/513). Verify VA publication separately before merging.

| Package | Published → candidate | Reason |
| --- | --- | --- |
| AC | 0.14.0 → 0.15.0 | Fixture extraction and wire bundle APIs |
| Board | 0.13.0 → 0.13.1 | Compatible bounds and audit corrections |
| Circuit | 0.18.0 → 0.19.0 | Public additions, numerical corrections, AC 0.15 |
| Board Field | 0.16.0 → 0.17.0 | Public SeriesLoop constructor takes AC Metal |
| Review | 0.3.0 → 0.4.0 | Ideal checks and exposed Circuit and Board Field types |
| Network, Schematic, VA | 0.12.2, 0.9.24, 0.1.0 | Unchanged relative to b62352c |

Publish AC and Board before their dependents and Review last. Check cargo-semver-checks with patch enforcement even on pre-1.0 feature lines. Verify the package graph and actual archive contents independently. Nominal dependency identity and numerical behavior require additional consumer tests. [Migration](../CHANGELOG.md) · [Model decision](osdi-evaluation.md) · [Audit](../gap_audit.md)

## December 2026 · published at 433a473

The [registry gap](https://github.com/ryancinsight/electra/issues/443) spans multiple releases of source changes under the same manifest numbers. This decision applies the existing [Atlas ADR 0068](https://github.com/ryancinsight/atlas/blob/main/docs/adr/0068-publish-on-version-change.md) and Electra's pre-1.0 version policy. It does not authorize a new publishing route. The [changelog](../CHANGELOG.md) gives migration steps.

## Decision

Use an explicit coordinated release. A patch of AC alone would retain incompatible public items under one Cargo compatibility line and leave the dependent packages bound to the older APIs. A workspace-wide bump would also republish the unchanged Network implementation. Keep the workflow triggers, provider order, permissions, trusted publisher and seven-member identity map intact.

| Package | Published → candidate | Evidence for minimum transition |
| --- | --- | --- |
| AC | 0.13.0 → 0.14.0 | Required generic parameter on `IbisTriple`, added `BeamLoad` field, replaced mixed-mode level methods |
| Board | 0.12.0 → 0.13.0 | Added required field to constructible `DrcReport` |
| Schematic | 0.9.23 → 0.9.24 | Internal KiCad connectivity fixes, including bus matching. No required public item change detected |
| Circuit | 0.17.0 → 0.18.0 | Removed noise fields and method, changed constructible reports and exhaustive errors, new AC dependency line |
| Board Field | 0.15.0 → 0.16.0 | Board and AC types cross the API. See `rail::Resistivity` and board verification inputs |
| Review | 0.2.0 → 0.3.0 | `BoardReviewSubject` and `SwitchingSubject` expose updated provider types |
| Network | 0.12.2 → unchanged | Unchanged manifest and crate tree since 9516d30. Shared README edits are documentation only |

The release graph starts with AC, Board and Schematic. Circuit depends on AC, Board Field on Board and AC, and Review on Circuit, Board, Board Field and Schematic. Use the existing Cargo release sequence. A partial upload requires checking the actual registry before retrying. Do not replace existing artifacts or infer that a tag proves publication.

## Gates

Compare each public API with its published baseline, preserve the frozen beta check, build and verify the packaged workspace, and run independent review and numerical tests against the integrated revision. Confirm the exact required CI results before merging. After publication check each index checksum, archive revision and manifest, then resolve all versions in a fresh registry-only consumer. Verify actual downstream migrations separately. The historic single-version consumer replay cannot qualify different Board and Network versions by itself.
