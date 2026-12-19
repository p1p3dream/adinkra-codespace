# A mixed-level completion and a single-120 quotient

## What the correction actually does

Use the scalar as a left Clifford order H via the top θ form. Write h for the invariant symplectic bivector of the charge spinor, Clifford antisymmetrized and scaled so its non-null eigenvalues are (16−2s)t on right level s, t²=δ. In a split normal frame this is iΣ aᵢrᵢ: the two 16s are dual via the alternating spin form. The constant factor can be fixed at a unit momentum by the creation and contraction normal form; rescaling p scales h by the same factor on normalized Clifford matrices. Only h² and δ enter the filter. Rescale the normal if using the archived alternative δ=−p² rather than −p²/4.

For any six-word marker copy Z in the exterior algebra on charge labels use the polynomial gauge variations generated on the left by

    c(Z) (h²−144δ)(h²+δ)^4,

where c denotes Clifford antisymmetrization. This is an actual mixed expression, not multiplication of an isolated θ⁶ field by a generic scalar. Its highest PBW term is Z wedge the tenth power of the symplectic bivector. It has degree 26, hence θ degree 6. Symplectic Lefschetz in dimension 32 identifies Λ⁶ with Λ²⁶ by this power (the raising isomorphism on every primitive string). Together with top contraction it gives an invertible equivariant change of the marker plane. All lower PBW terms carry powers of momentum and higher θ degrees. At non-null momentum the six-word matrices for every copy generate the entire left ideal H by the [audited marker test](../README.md). The generic left image is therefore exactly the complement of the right levels 2 and 14.

**Do not specialize that filter as the whole gauge map.** Its last right factor alone degenerates to h¹⁰ at null, of cokernel 64702 units of 65536 rather than 240, by the Boolean raising strings. Taking the saturated intersection of its generic image with H is an additional choice of gauge generators, not an assertion about specialization. This gives the two-copy quotient F₂. Below we enlarge the gauge image once more to keep only one 120.

## Selecting the other sign

In the actual [signed exchange convention](../../p05_full32_scalar_one120_selector-20261203.md) let P₂ select both levels, Γᵣ be the normalized product of the 16 radical generators and T the reflection on the right 120 with + on 84, − on 36. Use X=Γᵣ T on the right labels; this is the exchange, **not** Γᵣ alone. The archived positive selector also kept a spinor pair. Here select only

    P = P₂(1−X)/2,    N = H ∩ ker(right P over the fraction field),    F = H/N.

The compact generators preserve the two T spaces, and all mixed generators exchange them. Γᵣ implements the same reflection on the charge labels, so X commutes with Spin(10). It exchanges the two sheets and squares to one. Both choices descend by the same spin-frame and fourth-root check as the positive selector: the compensating reflection acts as X T and commutes with both. No separate sheet is selected over the ground field. The projector need not be regular at null. N can be specified as the polynomial kernel after clearing denominators **before** taking a fibre. It is a finite covariant submodule and contains the mixed variations above. Equivalently choose polynomial generators of N and include their rotation and charge spans; no gauge parameter equations of motion are needed. No explicit minimal list of gauge parameters is asserted.

All 32 charges preserve N and descend strictly. The quotient has rank 7,864,320, half in each parity. Generic joint simplicity follows from the matrix units of the full charge algebra and irreducibility of Λ³ of the ten-vector as Spin(10) multiplicity. This is not charge-only simplicity, nor simplicity against arbitrary polynomial submodules. The [vertex test](../../p05_117_transverse_restriction_20261212/regular/scalar_bridge/README.md) in particular rules out freeness there.

## Why the physical line survives projection

Use the two-slice order with Y={2,14}. Its null radical degrees have sizes 1,16,119,104 in active algebra units. Right multiplication by h on degree two reaches the entire degree-three layer. Its kernel on the unrestricted degree-two space is h times degree one, by the incidence relations and dimensions. After active removal the top therefore has character A* times (Λ²L−L), L the 16. The grading is inherited through even multiplication by h. Since Λ²L=36+84, this top contains one ordinary even intertwiner. The other ordinary one in F₂ occurs at degree two. These match the independent [archived filtration](../../p05_full32_scalar_physical_filtration-20261203.json).

On either even slice Γᵣ equals Γₐ as a right multiplier, since the product of all occupation signs is +1. In the basis b y_I the sign of moving Γₐ through the y factors is (−1)^|I|. The active right 84 at degree two has Γₐ=+1. The right multiplicity of an intertwiner must be 84 since the 36 has no match. The two ordinary symbols thus have X signs + and −, respectively. Equivalently use the [independent signed complement calculation](../../p05_full32_scalar_ordinary_ward-20261203.md): the coefficient of the degree-14 companion agrees on even radical counts and changes sign on odd counts. The degree-three lift can be taken as h times the degree-two invariant, so the sign is exact already generically. On this ordinary isotypic module the two distinct initial degrees give independent primitive lifts and the signs separate them integrally. We do not assume integrality on any other type.

Thus the surjection F₂ → F does not kill the top ordinary line on reduction: restricted to the active-removed invariant part the kernel is the other line. Formation of this part is exact over the trait by the regular active matrix factor and transverse reductivity. The top is killed by every radical, and null shears add radical labels to active ones, hence act trivially there. The generic transverse multiplicity in F is one, so this accounts for precisely one ordinary wave **submodule**, not all solutions of an equation.

A sharper kinetic failure follows without any rank scan. I⁴ F₀=0. Therefore I² on the two opposite fibres pairs to zero, and the rank of a regular Ward pairing is at most 2(1+16)·65536. Its kernel has dimension at least **5,636,096**, not 256. This rules out interpreting the ordinary line alone as the kinetic kernel. It neither constructs an independent physical equation nor verifies the ordinary component readout. The separate 583 origin count, 329273 matched defect, and ordinary +2 versus raw −4 normalizations are not changed.
