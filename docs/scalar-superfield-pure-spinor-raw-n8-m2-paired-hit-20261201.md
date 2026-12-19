# A paired physical class from a non-scalar \(m=2\) channel

1 December 2026. Continuation of the [paired-span veto](scalar-superfield-pure-spinor-raw-n8-paired-span-veto-20261201.md). Same raw \(N=8\) scalar, same \(44\) and \(84\) source singlets, and same fixed null chart. A second \(m=2\) covariant reaches the physical class if coefficients on the two inputs can vary independently. The full fifteen-operator family still cannot reach it with a single common input.

## Non-scalar channel and rank-26 witness

The [first \(m=2\) symbol](scalar-superfield-pure-spinor-raw-n8-m2-first-join-20261201.md) has three isolated scalar \(DD\) factors. The new contraction instead puts three rank-three \(DD\) forms in a triangle, with one vector-metric contraction on each edge. Each triangle vertex has one additional index: the first contracts with momentum, and the other two contract with two distinct \(\lambda C\Gamma D\) factors. The third \(\lambda C\Gamma D\) factor contracts directly with momentum. All derivative slots are exterior; both momenta are the same polynomial variable. This gives a Lorentz contraction at \((m,r)=(2,9)\) with no isolated scalar \(DD\) factor. Form order, metric signs and wedge normalization are fixed by the six numbered vertices in the receipt.

The reduced contraction groups terms by contracted form indices and sparse derivative masks. At the separating point it produces 28,514 nonzero terms, with three coefficients independently checked by direct derivative partitions. The two products were contracted in the archived 47/31 separating coordinates. Appending them to the previously saved columns changes the exact paired ranks as follows:

| Paired span | \(\operatorname{rank}[D,L]\) | \(\operatorname{rank}(d_3 L)\) | Physical dimension |
|---|---:|---:|---:|
| Upper slots plus first \(m=2\) symbol | 25 | 13 | 0 |
| Plus the \(DD\) triangle symbol | 26 | 13 | 1 |

Here \(D\) is the actual polynomial image of \(d_2\), of rank 12. The [channel receipt](scalar-superfield-pure-spinor-raw-n8-m2-channel-screen-20261201.json) includes a closed, non-exact field and its 30 coefficients on the two separately evaluated fifteen-column lists. This is a witness in the relaxed paired span, not a single operator acting on a common input.

## Exhaustive common-input check for these fifteen operators

Write \(t=a/b\) for the common input \(a u_{44}+b u_{84}\). The old paired span plus \(D\) is a hyperplane in the 26-dimensional actual field panel. The [common-input receipt](scalar-superfield-pure-spinor-raw-n8-m2-common-input-20261201.json) supplies a rational row that annihilates this entire hyperplane and gives \(-47825855447040(13t-4)\) on the new triangle product at finite \(t\). Because it is nonzero on an actual field value, this row does not merely annihilate the whole 26-dimensional panel in its 47-coordinate ambient space. At \(4:13\) every field remains in the old hyperplane, whose closed fields are all exact.

At every other ratio a non-exact class requires a nonzero coefficient on the new triangle, hence its closure column must lie in the span of the fourteen old closure columns at that ratio. Over \(\mathbb Q(t)\) the old and augmented closure ranks are 10 and 11. A nonzero augmented \(11\times11\) minor confines possible finite rank equality to \(13t-4=0\) and the roots of the irreducible quintic
\[
1362920066820t^5-630929083941t^4-31264298650t^3
 +34630858080t^2-8605849824t+429482240.
\]
At the quintic roots the ranks are still 10 and 11, certified over the exact number field. Infinity also has ranks 10 and 11. Thus all common ratios are excluded for these operators, including complex ratios. At \(1:1\) the joined field and closure ranks are 23 and 11, another exact zero for the physical dimension. No assertion is made about the rest of \(m=2\) or the lower slots.

Replay from the repository root:

    python3 scripts/offshell11/certify_quartic_pure_spinor_raw_n8_m2_channel_screen.py
    python3 scripts/offshell11/certify_quartic_pure_spinor_raw_n8_m2_common_input.py --channel-receipt docs/scalar-superfield-pure-spinor-raw-n8-m2-channel-screen-20261201.json

Measured local times: 15.24 s for the channel contraction and join, 0.91 s for the exhaustive pencil screen. No upper-slot contraction replay, dense panel, or GPU was used.

Receipt SHA-256:

- Channel and paired witness: 665c4756cbe34b57af4246360c55eadcc0d65d462734031f6f388b6fca394ece
- Common-input test: 0364279ee7a7e5be5cda7a051b22639c00d183602211b218f90cb3693c513574
