# Ambient Cartan ideal comparator at zero momentum

**The literal map H³(I(0)) → H³(A(0)) is surjective of rank 583.**
Its kernel contains one 65 and one 320 in the same bigraded Spin blocks
as the two ordinary types. Thus the ambient polynomial ideal field
cohomology has dimension at least 968, not 583. No selected gauge
or selected-117 fibre is computed by this result.

The coefficient sequence 0→I→A→B→0 is exact after zero-momentum
specialization, by the fixed lambda coefficient splitting. Its signed
differential is the Koszul operator λ∂θ. Internal degree n=λ-degree+
θ-degree is conserved. The long exact sequence gives the precise kernel
of the requested map as coker(H²(A)→H²(B)), and its cokernel as the image
of H³(A)→H³(B).

The pinned ordinary Betti comparison puts H³(A) in exactly two internal
degrees: n=6 has 1+65+165, n=7 has 32+320. In each of those degrees H²(A)
vanishes. The signed Cartan blocks have the following characteristics.
The displayed ranks are at the three consecutive arrows
λ=1→2→3→4, on Spin multiplicity spaces, not the full isotypic ranks.

| n | Spin type | multiplicities λ=1,2,3,4 | ranks |
|---|---:|---|---|
| 6 | 1 | 1,0,0,0 | 0,0,0 |
| 6 | 65 | 0,1,0,0 | 0,0,0 |
| 6 | 165 | 3,4,2,0 | 2,2,0 |
| 7 | 32 | 3,4,2,0 | 2,2,0 |
| 7 | 320 | 3,9,5,0 | 3,5,0 |

Thus H³(B) has none of the relevant target types in the required
internal degrees. For 65 and 320 the connecting map injects precisely
one extra corresponding type from H²(B) into H³(I). For the other three
listed blocks there is no kernel. Semisimplicity gives a split of
the resulting Spin representation at fixed n, not a preferred
chain-level splitting. Other kernel types are not enumerated here:
they require the remaining λ=2 Cartan syzygies and the H²(A) comparisons
in n=4,5. The rank of the requested map is already exact.

## Signed chain certificate

The script uses B_l=V(lω5). Inject each highest-multiplicity space into
the exterior coefficient of the highest line of B_l, as in the pinned
165 first-jet certificate. The four long simple raises must kill this
coefficient, and the (l+1)-fold short raise must kill it. The 32 weight
slots are indexed by five sign bits. Each elementary move includes
the exterior reordering sign. The characteristic-zero multiplicity
is independently the signed B5 Weyl alternant, summing exterior weight
multiplicities against the orbit of lω5+ρ. Therefore a modular constraint
rank equal to mask count minus that multiplicity identifies the full
rational highest-coefficient subspace, not just a finite-field estimate.

Top Cartan multiplication sees only deletion of slot 31; for increasing
exterior order its uniform sign is (−1)^(θ-degree−1). The appended
coordinate rows may omit that common sign without altering image rank.
After adjoining the deletion rows, the rank gains give characteristic-
zero lower bounds, since the unaugmented rank is already exact.
Dimensions and d²=0 bound these gains by the same values in the table.
For the 320 incoming λ=1 differential the three-dimensional source
already supplies the upper bound; the resulting one-dimensional
middle homology is genuine. No modular solution is treated as rational.

Replay: rustc -O --edition=2021 cartan-block.rs -o /tmp/p05-cartan-block-vertex
and run that executable from any directory. It uses no external input,
third-party crates, or physical panel. See cartan-block.log.
