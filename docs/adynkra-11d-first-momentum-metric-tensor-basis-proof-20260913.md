# Complete metric gauge and target tensor bases

The contract defines covariant graph tensors with three external slots,
including trace/divergence contractions and dual Clifford ranks. The exact
inventory supplies ambient dimensions 22 and 49 and ideal dimensions 3 and
17. The constructed coefficient minors attain these dimensions:

| Quantity | Gauge | Target |
|---|---:|---:|
| Graphs | 4580 | 12758 |
| Samples | 1024 | 2048 |
| Ambient rank | 22 | 49 |
| Ideal-first rank | 3 | 17 |
| Minor determinant mod 65521 | 24569 | 11319 |
| Two-sided inverse checks | 968 | 4802 |
| Inverse/tail residuals | 0 | 0 |
| Largest parallel-edge factor | 5760 | 14400 |
| Ordinary wall seconds | 3.297033 | 16.288316 |
| Memory-check wall seconds | 174.084641 | 876.331968 |

Both pass memory checking, synchronization checking, ordinary execution,
and deterministic replay. Gauge payload:
dc7fb683229956bae6245ccbee52b1dc14839b7d92074f8d954849d9daf67f48.
Target payload:
165754c56526b71546c30a29c958119c09da9aeeb75fa3ea434fa40b6511e165.

A nonzero minor modulo this prime gives independence over Q. Covariance
and the separately computed upper bound then prove completeness, not merely
sampled stabilization. The lambda-bilinear rank-one columns visibly belong
to the pure-spinor ideal and reach its upper bound. Their complements give
19 gauge and 32 target quotient basis tensors.

## Optimization-sensitive checker discrepancy and independent replay

The optimized serial combinatorics harness returns malformed exterior
partitions, with repeated indices, for all 90 gauge and 30 target cases.
The same source compiled with -G -O0 returns the correct distinct tuples
and passes all four modes. The optimized parallel harness also passes all
four modes. This is an observed build/context-sensitive discrepancy; these
experiments do not identify a specific compiler pass as the root cause.
The failed optimized serial runs are retained, not relabeled as passing.

Do not dismiss the discrepancy simply because tensor ranks look plausible.
A further producer independently enumerates the partitions by nested slot
choices and complementary bitsets. Its 810 table entries agree with the
parallel harness. It re-evaluates only the selected coefficient minors,
using these independent tables instead of the problematic inline call
pattern. All 484 gauge entries agree modulo 65521 and all 2401 target
entries agree as exact signed integers. Thus the actual independence
witnesses and exact target minor survive the independent replay.
All four modes pass, with payload
86a7bb7d0e6fe0ac27465e25d03f0f34831eb5dc81b4bab8ac2579bd34c47415.
The replay takes 0.347551s normally. The subsequent gauge differential
uses the independently constructed table as well.

The parallel catalog additionally checks all 76 external attachment
encodings, all 231 perfect matchings across occupied vertex subsets,
90 gauge partitions, 30 target partitions, and 90 parity sign controls.
Its payload is
3229ce860f46cd268e845ad48afa456cb2c5074f6018d9006bc0a68f4ff552d6.
The debug serial harness supplies an additional independent build result,
payload 0e1337563ef9240787c903e18a139a8e78c1ffaaf5b16a0daf602e2ca145646e.

## Arithmetic and boundary

Histogram/list symmetry checks, graph coefficients, minors and inverses
are device arithmetic. The target signed coefficient accumulation has a
conservative absolute bound below 5e15, using 90 lambda/theta allocations,
two metric placements, at most 28 masks in each of three lists, at most
10935 matching assignments and coefficient factor at most 8*14400.
This is within i64. Gauge modular accumulations are also within i64;
its signed minor replay is bounded below 4e15. No floating-point rank is
used. Host work is compilation, orchestration, hashing and input/output.

These bases do not yet give an actual gauge differential, source identity,
full supersymmetry comparison, off-shell formulation or irreducibility.
