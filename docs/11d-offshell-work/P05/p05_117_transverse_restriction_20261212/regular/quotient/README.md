# An irreducible generic charge quotient with the original wave, and its rotation obstruction

On the pinned standalone-117 family there is a matched quotient pair of free rank **65,536** on each term. Its generic representation under the 32 charges is absolutely irreducible, and the map from the transverse parent induces an isomorphism on all 256 nonzero-null field waves and their equation cokernel. It cannot retain the full transverse Spin(9) covariance under the regularity hypotheses below. This is not an irreducible 11D off-shell multiplet.

## 1. Actual quotient, not a proposed direct summand

Let R be the pinned characteristic-zero normal DVR, K its fraction field, δ the normal parameter, and E' → S' the [transverse matched pair](../../README.md). Its generically invertible arrow is D. In the [signed reference corner](../low/README.md) use the marked perfect tensor v and creator order (0,1,2,4,8,3,5,6). On the radical factor form

    n_i = Q_i Q_{15-i}/(2δ h_i),   P_vac = product_i (1-n_i).

These are generic K operators. Transport to δ=1 identifies P_vac with the rank-one projector onto mask zero, which belongs to the even-mask support X. No division by δ on the special fibre is permitted.

Take the full generic charge orbit of (1-P_vac) applied to the actual marked equation seed, with the active factor restored. Call it Y. Matrix units select every input column of the coevaluation except mask zero. Therefore Y is the charge simple times a multiplicity hyperplane of dimension 127, not the image of 1-P_vac on the whole module. The recipe descends over K by count conjugation and uses even words on the seed. Let S_0=S' ∩ Y and E_0=E' ∩ D_K^{-1}Y. These graded saturated lattices have rank 8,323,072. By [charge-only wave minimality](../gl4/README.md), D_0:E_0 → S_0 is an isomorphism over R. The rank-127 cut is not inferred from the old 538-mask screen.

Define the pair by the literal quotient

    E_bar = E'/E_0,   S_bar = S'/S_0,   D_bar [x] = [D x].

Both terms are free since the inclusions are saturated over the DVR. The archived signed equation convention descends, since both submodules are stable and D intertwines with the given suspension. Quotienting is not changing the original gauge equivalence by decree: this is a new matched presentation, with a comparison map from the original transverse one. It need not be realizable by local polynomial fields in eleven momenta.

## 2. What survives

The two-term kernel complex is an isomorphism in every fibre. Tensoring the exact sequence of pairs with the residue field remains exact because the quotient terms are free. Thus projection induces isomorphisms on the specialized kernel and cokernel, with the original charge actions there. Over R the cokernel is still W, a simple active 256 killed by δ. Consequently D_bar has 65,280 unit factors and 256 simple normal factors. The divided normal is natural: projection takes D x / δ to D_bar [x] / δ when D x is divisible by δ. Thus the ordinary comparison via the inherited isomorphisms retains the +2 component convention, not a renormalization of the raw -4 convention.

Generically the full charge algebra is Mat_65536(K) by the [split Clifford calculation](../../garden/README.md). Each quotient term has one column module, hence is absolutely simple, with parity ranks 32,768 and 32,768. This is minimal for any nonzero generic module of this charge algebra. There are no proper nonzero saturated matched charge subpairs in the quotient, by passage to K and saturation. The R-module is not simple in the unrestricted sense (multiplication by δ gives a proper submodule). The generic simple quotient cannot be realized by a regular charge-compatible matched section: that would embed a proper wave-bearing subpair of the parent.

## 3. Why a different Spin(9) lift cannot restore covariance at this size

Assume the same pinned charge labels and Spin(9) action on them, algebraic and regular over R, fixing δ, on the matched terms with equivariant D. In particular the active charge algebra is a regular matrix algebra and the equation cokernel is a single active 256 with its ordinary wave action. Remove the active factor equivariantly by taking Hom from the fixed active simple with its spin implementer. This operation is exact and commutes with reduction. The reduced cokernel is a one-dimensional representation of connected semisimple Spin(9), hence trivial.

The reduced special equation space must therefore have a trivial quotient. Its generic fibre must contain a trivial type as well: in characteristic zero the invariant projection on a regular transverse representation commutes with specialization. Equivalently lift the invariant through the finite jets by complete reducibility and pass to the completion. This argument would not apply to singular rotations defined only over K.

On a single generic charge simple the reduced equation space is the radical Clifford spin module Rq. Any two compatible implementations differ by a character, because the centralizer of the full charge algebra is scalar. There is no such nontrivial character. But the verified transverse character of Rq is 44 + 84 + 128, with **no trivial type**. This contradiction rules out even an alternative regular compatible Spin(9) action on this quotient. Physical rotations on the special cohomology can still be transported through its comparison isomorphism; they do not lift as required.

More generally a compatible generic reduced space Rq tensor M must contain a singlet, requiring M to contain the dual of a 44, 84 or 128. This gives a necessary generic size of at least 44 × 65,536 = 2,883,584 per term for this class. It is not a construction at that bound. The actual transverse parent has multiplicity the irreducible 128, so no proper inherited Spin(9)-equivariant generic quotient of it exists.

The result concerns only this fixed family, not strict local off-shell closure or a global action. The 583 ordinary origin dimension and 329273 matched-image defect are unchanged and separate.
