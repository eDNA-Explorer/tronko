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

No `v2.0.0` or `v2.0.1` tag exists, so no release holds a model built before these changes.
The first 2.0 releases are `v2.0.2`, published from 2026-12-15 (#164).
