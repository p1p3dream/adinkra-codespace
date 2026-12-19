# Exact target seeds for the homogeneous graviton correction class

The preceding complete character inventory reduces this class to 13 maps.
This certificate constructs the 12 target highest-weight vectors those maps
require, with the 935 target at degree 8 used by two distinct source maps.
The exterior targets are represented at dual degrees at most 12.

## Exported seed order

| ID | Exterior degree | Orthogonal highest weight | Dimension |
| --- | --- | --- | --- |
| 0,1 | 12 | (2,2,0,0,0) | 1144, two copies |
| 2 | 8 | (2,2,0,0,0) | 1144 |
| 3 | 4 | (2,2,0,0,0) | 1144 |
| 4 | 12 | (4,0,0,0,0) | 935 |
| 5 | 8 | (4,0,0,0,0) | 935 |
| 6 | 10 | (4,1,0,0,0) | 7293 |
| 7 | 8 | (4,2,0,0,0) | 28798 |
| 8,9,10,11 | 0,4,8,12 | (0,0,0,0,0) | scalar |

Binary weights are doubled. Masks are the canonical sorted exterior basis.
Every vector is normalized to primitive integer content and positive first
nonzero coordinate. Existing degree-12 fixtures are treated as inputs,
not trusted conclusions: all five simple raising maps are checked exactly.
The two 1144 vectors are independently nonzero and have a nonzero two-row
minor modulo 1,000,000,007, so are independent over characteristic zero.

Invariant symplectic contraction produces the smaller-degree vectors.
Scatter and independently gathered contraction coefficients agree exactly.
All intermediate vectors are normalized and checked highest and nonzero.
Scalar vectors use products of the invariant pair coefficients for pairs
(a,31-a), with coefficient (-1)^popcount(a & 21); highest-weight checks
also verify this convention directly on each exported scalar.

For the missing 28798 seed the complete weight space has dimension 52.
The stacked five raising maps have modular rank 51. Rational reconstruction
produces an integer vector whose full raising residual is exactly zero.
Thus it is a genuine characteristic-zero vector, not a modular candidate.
The known target multiplicity one and the other known multiplicities from
the preceding character inventory prove that these seeds exhaust the
required target highest-weight spaces.

## Checks and arithmetic

There are 1,714,788 raising checks, 24,474 independent contraction checks,
and 53 changed-coordinate raising terms across the validated seeds.
Sixteen intermediate/final vectors were normalized; twelve are exported.
The largest normalized coefficient is 12,600. Before normalization each
contraction sums at most 16 coefficients bounded by 10^9. Raising sums
at most 32 such coefficients. Signed 64-bit arithmetic is safe. Modular
products use 64-bit intermediates and modulus 1,000,000,007. Reconstructed
vectors are checked by integer raising maps before acceptance.

Memcheck, synccheck, normal execution and replay all pass, with identical
payload 82d35901dc77cfda838a914874f757d88ba40cca61fe282415cb4aee8707c025.
Normal/replay wall times are approximately 0.376/0.372 seconds. The
scientific calculations run on the GPU; orchestration and file handling
remain host operations.

These are target seeds, not the full 13 source-to-target Clebsch maps.
Actual source multiplicities, duality normalization, constraint equations,
and the resulting supersymmetry orbit still require construction and tests.
No smaller multiplet or irreducibility theorem is claimed.
