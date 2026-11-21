# Leading coaction: exact finite inventory

Input W=S tensor V tensor S has dimension 11264. Over the complexified
Lorentz category, at total internal degree six, the device gives:

| Target | Ambient | Ideal | Quotient |
|---|---:|---:|---:|
| Sym^3(S) tensor Exterior^3(S) | 207 | 96 | 111 |
| Sym^2(S) tensor Exterior^4(S) | 134 | 19 | 115 |
| S tensor Exterior^5(S) | 43 | 0 | 43 |
| Exterior^6(S) | 6 | 0 | 6 |

The prior pure-spinor resolution has only the bosonic-field homology at
internal degree six. Direct Weyl counting gives four equivariant maps
from W to Sym^2(V) plus Exterior^3(V). The preceding gauge strand is exact,
so its image has dimension 115-43+6=78. The closed target has dimension
82. These are dimension bounds, not measured ranks of a new differential.

The full multiplicity list is [207,96,134,19,43,6,4,1,1,1,1]. Fifteen exact
weight histograms obey their dimension totals and Weyl reflections. An
independent exterior-product dynamic program agrees at all 28975 checked
coefficients. The 3840-term signed Weyl sums and unsigned controls are
exported. A conservative absolute-sum bound is below 1.3e15, inside i64.
Histogram multiplicities fit i32. No floating-point decisions are used.

All four modes pass with identical payload
834f58f1d8da7f2606e27cade1e4e1c8d51850aab03646dce32a64e4024f2cd7.
Normal 0.203074s, replay 0.228918s. Scientific arithmetic is GPU work;
host work is compilation, orchestration, IO and hashes.

The contract proposes a smaller complete closed-space certificate using
exact Gaussian-rational pure-spinor evaluations. No rank-82 measurement
minor, coaction normalization, source convention join, or irreducibility
result is supplied by this inventory alone.
