# The 7,865-dimensional PBW30 target lifts in two complete fields

The pure quadratic strict flat three-form target of doubled highest weight
\((4,4,4,0,0)\) has a normalized lift from the unchanged frozen source modulo
257 and 269. Both witnesses pass the **entire** literal row layout. The
first incompatible band of the older momentum-degree-two test therefore
does not persist at the degree-three cutoff in either recorded field.

| Check | At 257 | At 269 |
|---|---:|---:|
| Degree-three frame highest covariants | 216 | 216 |
| Degree-three scale highest covariants | 2 | 2 |
| Source columns including the previous 76 | 294 | 294 |
| Coefficient rank on 239,867 fitting rows | 233 | 233 |
| Augmented rank on the same rows | 233 | 233 |
| Complete literal three-form rows verified | 171,676 | 171,676 |
| Complete literal metric rows verified | 161,878 | 161,878 |

The 216,168-column root matrix for the frame has 991,290 rows.
The degree-three scale uses 168 columns and 544 rows. The GPU
recovers the compact kernels after sparse elimination. The restored
bases obey every original finite-field root equation and have the
same ordered identity rows in both fields. The character ceiling
and the modular minors also determine the rational root dimensions;
they do not construct a rational lift.

The GPU solves the fitting rank problem and exports a normalized
kernel vector. The weighted source reconstructed from that vector is
then run on the complete layout through PBW degree 14, rather than
assuming that untested bands vanish. An independent archive replay
reconstructs the normalization from the classified donor and checks
all 333,554 output rows per field. The full-layout replays use
\(i=16\) modulo 257 and \(i=82\) modulo 269.

A separate fixed 233-pivot square supports common-normalization
reconstruction. The cached literal rows reproduced all
233 by 294 evaluated entries on an independent route replay.
Both baseline primes also have independent plus and minus solves
for these pivot rows. The continuation queues sixteen further
fields behind the larger family's active residue batch. Pairing
selected rows is not the same as a complete second-embedding replay.

The scalar quadratic donor already has an exact rational lift.
Both nonscalar quadratic families now have complete two-field
lifts. This does **not** settle their characteristic-zero lifts,
higher or mixed PBW targets, or the independent off-shell source
gauge operator.

[Signed source layout, field receipts, and independent replay](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-flat30-7865-degree3-field-20261120/).
