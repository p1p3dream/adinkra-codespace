# Independent checks: field quotient, not the equation kernel

## Local endomorphisms by a resolution

This second proof does not use the two coordinate cuts. It assumes the [polynomial comparison](../../../../../adynkra-11d-finite-koszul-comparison-20260913.md) with the bound exact resolution, as for the generic census. No transfer of a strict supersymmetry action through the comparison is used.

Let the Clifford order over the momentum ring have generators qₐ and relations qₐqᵦ+qᵦqₐ=2Bₐᵦ. On Aⁱ let q act by (−1)^(i−3)Q. Then D intertwines the actions, and the action on A³ is unchanged. Ordered square-free words on the top θ form constitute a basis by triangularity; the Clifford relations span by reordering. Thus the terms of the initial resolution are free even over this order, using the underlying ungraded modules.

Lift an endomorphism of the field cokernel to the resolution successively by projectivity. Specialize this chain map at the origin and keep its degree-zero exterior coefficients Pᵢ. The differentials there are linear in exterior generators, with coefficient maps multiplication by λₐ up to one common sign per arrow. Intertwining modulo the square of the exterior radical gives

    P_(i+1) λₐ = λₐ Pᵢ     (i=0,1,2).

The possible signs cancel on the two sides. Thus all Pᵢ are the same scalar on their spaces, starting at Γ₀. Idempotence on the cokernel suffices; the lifts need not be idempotent. The top, radical and Nakayama argument now gives the same local decision. This argument does not assume every endomorphism of the special fibre lifts.

For an independent check on the special fibre alone, the [length-nine resolution](../../../../../adynkra-11d-pure-spinor-finite-comparison-20260912.md) gives depth at least 32−9=23 at the homogeneous maximal ideal of Γ. Over an infinite field choose two successive regular linear forms by avoiding the finitely many associated primes, also after the first cut. This suffices in the descent argument regardless of the chosen spin basis.

## Puncture and support

The finite perturbation contractions in the polynomial comparison specialize at every momentum: they have finite index bounds and only constant denominators. At any nonzero residue momentum there is a functional taking p to 1. Contracting with it splits the exterior sequence; the symmetric and spinor gradients are injective there as well. So H² of the specialized source complex vanishes. Using the free T-resolution of M through degree three gives Tor₁(M,κ)=0 there. Over the local ring this forces M free by minimal presentation and Nakayama. At zero its depth is at least eight. Any torsion would be supported only at zero, contradicting positive depth.

Alternatively, to check extension over the vertex local ring, the excluded locus misses all height-one primes, since its dimension is at most one. The preceding freeness and depth imply that M is reflexive over this regular ring. Intersecting the height-one lattices in the generic fibre recovers M. Any endomorphism regular on the open preserves every such lattice, hence preserves M. No choice of frame for the selected raw gauge at the vertex enters.

## Exact executable checks

* [vertex.rs](vertex.rs) uses the split spinor Λ(k⁵), the ten wedge/contraction operators and parity as the eleventh Clifford generator. The pairing is the top wedge coefficient with sign (−1)^(j(j+1)/2) on first degree j. All eleven pairing-times-gamma matrices are checked symmetric. Polarizations of a split vector basis only rescale generators of the ideal. Primitive integer elimination gives the ranks of the quadrics and of all their linear multiples after zero, one and two coordinate cuts. The dimension differences check injectivity by the multiplication exact sequence in each degree. Replacing one cubic by a duplicate must lower rank by one at every cut.
* [census.rs](census.rs) builds complete symmetric characters, subtracts the actual low-degree relations and sums all 1920 signed Weyl images of doubled ρ=(8,6,4,2,0) to extract each requested multiplicity.
* [check.rs](check.rs) instead uses Newton identities, enumerates all subsets of the opposite polarization, factors the Weyl denominator over positive roots, then folds shifted weights against the virtual coefficient character. Singular terms vanish. It checks positivity, the Weyl dimension sum 337248256 and every highest weight satisfying w·(w+2ρ)=117 in doubled coordinates. The two types exhaust this label. Both routes also give four scalars and four vectors. The latter controls concern multiplicities, not charges acting trivially.
* Compare [vertex](vertex.log), [direct census](census.log) and [independent census](check.log). From this directory run `sh check.sh`. These small algebraic tests do not read individual physical matrix rows or rerun the archived wave computations.

The charge-only top argument applies to an even projector on the literal quotient commuting with every charge. A projector only in a derived category, or one normalized with inverse momentum powers on a smaller open, does not meet those hypotheses.
