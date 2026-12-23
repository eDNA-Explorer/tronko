# tronko version history

What each tronko code version changed in the reference databases it builds.

A release is `<marker>_tronko_vX.Y.Z`.
`X.Y` is the tronko code that built it, the `VERSION` file.
`Z` is the number registered for the rcrux version its sequences came from (`scripts/rcrux_number.py`), so it says nothing about tronko's code.

Add an entry in the pull request that raises `VERSION`.
A pull request that changes the database a build writes but merges with the `no-version-bump` label adds a dated "no version change" entry instead.
A change that leaves the database as it is needs no entry.

## Entries

- **2.0** (2026-12-07, #95): The first version that names releases.
  Below 2.0 the number counted a marker's own releases and named no code: `v0.x` are the legacy databases and `v1.0.x` the first builds from rcrux releases.
- **2026-12-08, no version change** (#99): A partition tree from FastTree or VeryFastTree is rerooted on its longest branch with `nw_reroot`, as RAxML trees already were.
  Before, its root was a seeded random choice.
- **2026-12-09, no version change** (#120): `tronko-build` moves a parameter that sits on its upper bound 5% inside the bound.
  Before, the sign flipped, and a build either stopped or wrote some trees from an invalid model.
- **2026-12-10, no version change** (#149, #155, #161): AncestralClust fixes.
  A sequence far from every cluster goes to the nearest one, a cluster's root is read at its real length, a round's threshold counts every cluster, and the clusters are the same on arm64 and x86-64.
- **2.1** (2026-12-23, #233): Trees are split by leaf count, at most 5000 sequences each (`PARTITION=min_leaf`, `MIN_LEAF=5000`, `tronko-build -v -f 5000`), instead of by sum-of-pairs score at 0.1.
  Every other build setting is as in 2.0.
  On the CO1, ITS1, MiFish and 12SV5 mock communities it scored a higher species F1 than the 2.0 models on 7 of 9 mocks (`docs/tronko-assign/min_leaf_review.html`).
  The first 2.1 releases are built from rcrux v5.3.0, so they are `v2.1.3`.

No `v2.0.0` or `v2.0.1` tag exists, so no release holds a model built before these changes.
The first 2.0 releases are `v2.0.2`, published from 2026-12-15 (#164).

## Release numbers

`Z` in `<marker>_tronko_vX.Y.Z` is the rcrux version the database was built from, as registered in `RCRUX_NUMBERS` (`scripts/rcrux_number.py`):

| rcrux version | `Z` | tronko 2.0 | tronko 2.1 |
|---|---|---|---|
| v5.0.x | 0 | `v2.0.0` | `v2.1.0` |
| v5.1.x | 1 | `v2.0.1` | `v2.1.1` |
| v5.2.x | 2 | `v2.0.2` | `v2.1.2` |
| v5.3.x | 3 | `v2.0.3` | **`v2.1.3`** |

A new rcrux version is added to `RCRUX_NUMBERS` and to this table, with the next number, before its first tronko build.
