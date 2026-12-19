# Only two H33 signatures survive the full-visible rank-four allocation screen

For the fixed c=0 returns, a rank-four H33 must have inertia **(2+,2−) or (3+,1−)**. This is a necessary sign condition on H33, not an existence test.

The [augmented mismatch argument](p05_doublet_carrier_rank4_augmented_pair_no-20261202.md) leaves the ordered pairs (2,3), (3,2), (3,3). On a tensor with augmented rank s and restricted-core indices a,b, the square has indices (9−3p+s+a, 5−3n+s+b), with 2s+a+b≤7 and H33 indices p,n. A full tensor must accommodate these directions and has a fixed negative evaluation. This already excludes (1+,3−) on the necessary rank-three side. Entirely nonpositive H33 also fails.

For **(4+,0−)** the rank-three side has at least eight negative directions. But of the 4,032 [archived shared c=0 allocations](p05_doublet_carrier_spin4_complement_signed_joint-20261202.md) admitting that high signature before this test, every one assigns at least two positive slots to **each** of the two nine-slot tensors. Neither tensor can accommodate eight negative directions. It is essential to use the allocation for the same H33 signature, rather than a free nine-slot signature on each side.

| H33 inertia | Prior allocations | Augmented (2,3) | (3,2) | (3,3) |
|---|---:|---:|---:|---:|
| (0+,4−) | 864 | 0 | 0 | 0 |
| (1+,3−) | 6,048 | 0 | 0 | 0 |
| (2+,2−) | 11,232 | 3,456 | 3,456 | 2,880 |
| (3+,1−) | 9,216 | 3,456 | 3,456 | 2,880 |
| (4+,0−) | 4,032 | 0 | 0 | 0 |

Each count is distinct allocations for that column only; the same allocation can appear in several columns. The checker enumerates allowed restricted-core indices and tests both tensor capacities in the same roster row. It does not test the shared metric equations. [Checker](../../../scripts/offshell11/p05_six_rank_four_augmented_signatures.py) · [Counts and allowed pairs of tensor capacities](six-rank-four-augmented-signatures-20261202.json).
