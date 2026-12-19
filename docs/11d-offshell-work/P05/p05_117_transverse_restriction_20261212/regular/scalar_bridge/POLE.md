# The scalar 117 splitting class: precise support and order

Over A=k[p₀,…,p₁₀] in characteristic zero, write q=p² and H for the 32-charge Clifford order with its PBW basis. The raw scalar V identifies with H by acting on the top θ form. Let U be the generic scalar 117 isotype and L=V ∩ U in the fraction field. For the extension of left H-modules

    0 → L → V → V/L → 0

the annihilator over A of its class in Ext¹_H(V/L,L) is exactly **(q⁸)**. In particular its support is the null cone, of transverse order eight at its generic point. This statement concerns a specific extension of the raw scalar, not the order of the kinetic operator, a wave, or the 329273 defect.

## Lower bound for arbitrary charge lifts

Multiplication by f kills the extension class precisely if f times the identity on L extends to an H-map V → L (apply Hom_H(−,L)). Composed with the inclusion this is right multiplication by an integral element y of H. On the generic split matrix algebra, the selected left ideal consists of matrices supported on rows in the sense of **row vectors belonging to the right Fock multiplicity subspace** P of degrees 3 and 13. Equivalently, in a basis adapted to P, only the corresponding columns may be nonzero. Right multiplication has range in P on row vectors and acts by f on P. It may have any off-diagonal block into P.

Choose Fock chirality χ=(-1)^degree. On P it is −1. Thus tr(χ y)=−1120 f in the 65536-dimensional simple, regardless of the off-diagonal block. The trace is unchanged by writing the right action as a transpose. Chirality is the normalized volume element. In an orthogonal basis every nonconstant Clifford word has trace zero by conjugating by a generator, so tr(χ y)/65536 extracts the top PBW coefficient in a normalized oriented basis. In the original fixed charge basis this equals its top coefficient times a nonzero constant times q⁸: det B is a nonzero constant times q¹⁶ by Clifford multiplication by p and the nondegenerate charge pairing. Equivalently it is the unique invariant of this degree up to scale. Changing orientation only changes the sign convention. Thus q⁸ divides f. This does not assume the lift respects rotations.

## Upper bound by the canonical projection

Off q=0 the isotypic projector P₁₁₇ is regular. Use the stabilizer algebra on p-perpendicular space, with metric projection 1−p⊗p♭/q; subtract the Clifford spin implementer using B inverse. Both use only powers of q in denominators. Spectral interpolation in the corrected Casimir uses distinct constant eigenvalues from the [census](bridge.log). The resulting charge endomorphism is right multiplication by a generic Clifford element.

At the height-one prime of q, B diagonalizes over the DVR with sixteen units and sixteen uniformizer times units. Indeed slash p has rank sixteen at nonzero null p by the Clifford relation with a null partner, and the determinant has valuation sixteen. After adjoining unit square roots and t with t²=q, rescale the last sixteen generators by 1/t. In the normalized frame the canonical projector has integral coefficients: use a null Witt pair k,l with k·l=1 on the local chart, so p=k+(q/2)l. One may take l a fixed null vector divided by its pairing with p and k=p−(q/2)l. Complete the pair over the DVR after an unramified splitting extension. The boost k↦t k, l↦t⁻¹ l sends k+(q/2)l to t(k+l/2). The spinor has the two boost weights ±1/2, each sixteen times. Including the common Clifford rescaling for the overall factor t gives generators transported to the unit-momentum algebra with factors 1 and t. The reverse transport therefore introduces at most sixteen factors of 1/t in a PBW word. This proves the pole bound eight in q, including in the original integral frame.

There are no other possible height-one poles, so q⁸P₁₁₇ is polynomial by normality. Its image is in L and its restriction to L is q⁸. The argument descends because the isotype is defined by the rational Casimir. The null divisor is irreducible and q=−4δ on the archived normal trait, so the transverse order is unchanged.

## Independent coefficient check

In the split rest Fock model the sixteen commuting occupation signs are products of one active and one normalized radical Clifford generator per mode up to phase. The diagonal selector for counts 3 and 13 has signed Fourier coefficient at subset size j equal to

    2⁻¹⁶ Σ_{r=3,13} Σ_i (−1)^i binom(j,i) binom(16−j,r−i).

Complement symmetry removes odd sizes. At size sixteen it is −1120/65536, giving the top term. [pole.rs](pole.rs) checks all signs by a full Walsh transform of the occupation indicator, inverts on all seventeen weights, and rejects omission or reversal of the top term. The trace argument, not just the canonical projector calculation, rules out an alternative lower-pole retraction.
