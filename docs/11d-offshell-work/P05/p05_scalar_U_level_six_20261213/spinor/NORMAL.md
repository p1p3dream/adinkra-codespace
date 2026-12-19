# One massless multiplet versus a strict Ward kinetic

**Conditional obstruction, not a theorem of absolute irreducibility.** In the following finite linear category a regular supersymmetric kinetic pairing cannot have just the ordinary massless 11D multiplet as its kernel modulo gauge. Changing the number or Lorentz types of the starting fields does not help within this category. No classification of all possible equations or global nonlinear actions is implied.

## Assumptions that matter

Work after complexification. Restrict to an **unramified** normal through a nonzero null momentum: O = C[[δ]], p = k + δ l, with opposite −p using the same δ. Use the [normal pair](../../p05_full32_scalar_normal_pair-20261203.md) with null vectors (e₀ ∓ e₁)/2. For the time and first space matrices I,−T the positive Gram has eigenvalues 1 and δ, sixteen each; no fourth root is used. Choose an active generator basis and any unit radical label r, so r²=δ. The active algebra on the special fibre is Mat(256,C).

* M₊, M₋ are the **actual** fields modulo incoming gauge on this trait, finite free over O. It suffices to start with finite fields and a saturated gauge image here. No freeness is assumed at zero momentum. Gauge-for-gauge relations are allowed.
* All 32 charges act regularly and close exactly on these modules. They may close modulo genuine gauge on representatives, not modulo equations. The opposite fields are identified by the actual even integral spin lift g of the reversal of k and l, acting on charge labels by iT. This is a hypothesis on lattices, not just on spectra. In an algebraic Spin(11,C)-equivariant presentation this lift is the product of the two Clifford unit vectors of the reversal plane, up to sign; the time unit requires a factor i. Its conjugation reverses that plane and fixes the transverse space. In transported coordinates the opposite labels thus carry the inverse phases −i and +i.
* The physical test is the **whole** kernel of the reduced regular Ward kinetic K:M₊→M₋*, not a selected subspace, index, further cohomology or independent equation. With P field parity the [opposite Ward convention](../../p05_full32_scalar_opposite_ward-20261203.md) is K Q₊ = (P Q₋)ᵗ K. The target square has the correct positive sign because P anticommutes with Q₋. K is even. No additional symmetry of K is used.

## A first-jet argument

Write W=ker K₀, where 0 now denotes δ=0, **not** zero momentum. If dim W=256, W is a simple active module. Each r₀ kills W: its kernel there is nonzero by square zero, and stable under all active charges by anticommutation. More generally suppose every radical kills W, as for a positive unitary massless spectrum with self-adjoint real charges.

The intrinsic first normal sends w to [Kx/δ] in coker K₀ for any lift x of w. A different lift changes this by an image. If the normal vanishes on w, subtract δ times an appropriate field to arrange Kx ∈ δ²M₋*. Since r₀w=0, write rx=δy. Then

    δ Ky = K rx = (P r₋)ᵗ Kx ∈ δ² M₋*,     δ ry = r²x = δx.

Cancel δ on both free terms. Thus y₀ is in W and r₀y₀=w, forcing w=0. The first normal is injective even for a rectangular intertwiner with free target. For a square one it is bijective. Equivalently, in Smith coordinates every nonunit diagonal entry has order exactly one; a zero or a higher order would lift a nonzero kernel vector to order two. Generic invertibility is a consequence, not assumed.

Independent check in the one-simple case: C=coker K has simple active top C/δC by squareness. The target radical kills this top by the same kernel argument. Then δC=r²C ⊂ δ²C, so δC=0 by Nakayama. This also rules out free cokernel and higher powers without choosing a lift.

## Why the opposite sign changes the answer

The [unramified determinant lemma](../../p05_full32_unramified_fock_ward-20261203.md) gives ord det K divisible by 512, for the ordinary determinant of the full even map. To see the two divisibilities: use a reference exterior lattice on sixteen generators, eight hyperbolic pairs of weight 1 and eight of weight δ. On each simple and its transported opposite the complement wedge pairing, with generator phases (−1)^parity-shift times the opposite phases above, is a unit Ward reference. Indeed moving insertion past a word gives its parity sign; contraction gives the same sign by the top wedge Leibniz identity. The phases square to −1. The ratio with K commutes with the generic Mat(65536) action, hence contributes a multiple of 65536. Comparing the actual lattice with the reference through their intersection gives a signed index in 256 Z by the active action on each residual layer. The **same** change occurs in the other slot by g. Thus

    dim W = ordδ det K ∈ 65536 Z + 2·256 Z = 512 Z.

In particular 256 is impossible. More generally an entirely radical-trivial kernel must contain an even number of active simples. This sharpens the [common even-order necessity](../../p05_117_coupled_aux_gate_20261209/theorem/higher-normal.md): there is no even-order escape for one simple. It is independent of the [single scalar rank argument](../mixed/WARD.md). Neither result means that a second simple suffices, nor that every solution space with extra modes is unitary.

## The torsion alternative and a gauge test

If the actual finite quotient M has δ-torsion T, an O-valued pairing kills it identically. T/δT injects into M/δM since M/T is free. Hence it injects into W. If W is one simple and T≠0, this is **all** of W. In that case rT⊂δT and δT⊂δ²T force T to be killed by δ. The quotient by T has no kinetic zero at all. The apparent wave comes entirely from a drop in the gauge image, not a first-normal kinetic response. This does not discard such classes by convention.

For finite free raw fields V and parameters G₁ with gauge map d, and any declared G₂→G₁ of identities, this alternative forces at least 256 extra specialized parameter cycles. In fact ker(d₀)/red(ker d) is Tor₁(M,C): factor d through its image, free over the DVR, and reduce the two short exact sequences. The reduced G₂ image lies inside red(ker d). Thus exactness at the specialized parameters is sufficient to exclude the torsion loophole. Conversely one cannot silently replace a gauge image by its saturation at a rank drop.

## What remains possible

An unrelated equation target, nonintegral change of opposite lattice, closure up to equations, or taking physical states in another cohomology is not tested by this contradiction. A smaller strict representation with no Ward kinetic is a different question. The ordinary 583 at p=0, the matched-image defect 329273, and the nonzero-null 256 count different objects. No physical normalization, including ordinary +2 versus raw −4, is extracted here. The proof is about linearized symbols, not a claim of off-shell closure of a specific supergravity theory.
