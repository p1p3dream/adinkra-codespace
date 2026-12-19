# Generic charge splitting does not split the regular matched pair

**Decision.** On the pinned normal DVR R of characteristic zero, the transverse single117 pair E' → S' is indecomposable for the 32 charges and the equation arrow together, even if the proposed projectors need not commute with transverse rotations. It is **not** irreducible in the sense of excluding proper saturated charge subpairs. In particular the proper intersections from any generic multiplicity line exist but have no compatible regular complement.

## Object and assumptions

Use the [transverse restriction](../README.md) and [charge splitting](../garden/README.md) of the actual selected wave seed. The normal parameter is δ, K is the fraction field, and k is the residue field. The matched free lattices E', S' have rank n=8388608. D:E'→S' is generically invertible, its cokernel W is killed by δ, and W is one simple 256 for the active matrix algebra over k. The active action on the cokernel uses the archived equation suspension. E', S' are preserved by H=Spin(9) on the transverse space, acting trivially on δ. The actions are algebraic on the coefficients: this is the constant transverse subgroup of the original finite ambient tensor action, preserving the genuine gauge quotient and the intersections with the invariant generic spaces. No averaging of the noncompact momentum orbit, or of δ-dependent changes of frame, is used.

A regular splitting would give even R-linear idempotents (P,T) commuting with the charges on their respective terms and satisfying T D = D P. No condition that P or T be H-invariant is imposed. The signed differential convention has no extra sign here because both maps are even.

## Proof by transverse averaging

1. Let B be the algebra of such regular endomorphism pairs before imposing idempotence. H acts by conjugation on B: it rotates charge labels among themselves and preserves D. Every b in B acts on W by a scalar χ(b) in k, since the active algebra acts as the full matrix algebra. This unital algebra character is invariant under H-conjugation.
2. The characteristic-zero Reynolds projection to H-invariants is R-linear and commutes with reduction and equivariant maps, including b ↦ χ(b) and the field trace. More explicitly, on any finite coefficient space use the projection onto the trivial isotype along its nontrivial isotypes. For a completed DVR take this projection on every finite jet, compatibly. Equivalently the transverse representation on the finite free lattices is obtained with constant H-types by splitting their free multiplicity modules. No integrality of a generic Clifford projector is assumed.
3. The averaged field endomorphism is scalar by absolute simplicity under charges *and* H on the generic transverse V. Its equation partner is the same scalar because D is generically invertible. Its value must be the normalized ordinary field trace c=tr(P)/n, by trace invariance. Because n is a unit, c is regular. The average need not be idempotent. Its action on W is still χ(b), so for every b=(P,T) in B,
   
       χ(b) = tr(P)/n mod δ.
4. For an idempotent, χ is 0 or 1. A generic charge projector selecting r simple copies has ordinary trace 65536 r, hence χ=r/128 in k. Characteristic zero forces r=0 or 128. The idempotent is therefore zero or the identity generically, and hence on the free lattices. This proves indecomposability. Equivalently a generic nontrivial charge projector and its D-conjugate cannot both be regular in the actual matched frames.

## What this decides

A proper graded charge line in the multiplicity space gives a proper saturated charge-stable subpair by intersection, as the generic Clifford algebra is split. The field and equation inclusions split separately as bare R-modules. The theorem excludes a *joint* charge-compatible retraction of that matched inclusion. It does not exclude an embedded wave-bearing subpair by itself, prove irreducibility of the fields alone, or compute which quotient of an integral flag bears the wave. It does not decide the opposite Ward pairing, native local 11D closure, or a global action. It applies to V, not by the same argument to the two-sheet full generic U. This is not a new physical evaluation.

See [a separate proof](AUDIT.md). The two Rust checks use only the previously authenticated generic dimensions and the simple-wave hypothesis, not a large matrix replay. Run sh check.sh here.
