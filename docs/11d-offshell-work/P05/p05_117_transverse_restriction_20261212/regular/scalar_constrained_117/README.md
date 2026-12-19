# Constraint before quotient: one wave, but not the marked 117

The [direct 117 quotient](../scalar_null_117/README.md) of the unconstrained 11D scalar has no ordinary active simple killed by all sixteen radical charges. **Imposing a constraint first changes that answer to exactly one**, with the physical grading. This is a new strictly charge-stable subquotient on the nonzero-null normal trait, not a field identification with the marked standalone-117 complex. In fact their equation modules can be distinguished with five charges. And the new pair fails the [regular kinetic test](RESPONSE.md).

## Object and symmetry

Work on the characteristic-zero DVR transverse to nonzero null momentum, with δ=−p²/4. Write V for the scalar, identified with the regular Clifford order by acting on the top θ form. In the generic right multiplicity oscillator keep either or both pairs of **Fock**, not θ, levels

* 2 and 14: two 120s, corrected Casimir label 84 (not the physical 84);
* 3 and 13: the two 560s of label 117.

For X=2,3,23 let N_X be the intersection of V with the generic kernel of the corresponding right projector, and F_X=V/N_X. The corrected Casimir selects all copies here by the [census](../scalar_bridge/bridge.log): the top weight of exterior two is (2,2,2,0,0) in doubled coordinates, giving the 120, and the dual gives the other copy. In particular this operation does not choose just one of two equivalent copies. The simultaneous selection is their sum. The projectors are rational, but the kernels are saturated, defined without applying any inverse momentum to a field. For example clear the denominators of the corrected Casimir projector and take its kernel **before** reduction. Its matrix evaluated at δ=0 need not define the specialized kernel.

Use the constraint and gauge relation

    E = N₂ / N₂₃ = ker(F₂₃ → F₂),    N₂₃ = N₂ ∩ N₃.

This is not a surjection from V. The charges and little group act by restriction and descent, so their algebra on E is inherited without using equations. All displayed quotient lattices are finite free on the trait. The exact sequences with these free quotients remain exact on reduction. In particular E embeds into F₂₃ also on the special fibre. Generically E has precisely the 117 content, rank 65536·1120 = 73,400,320. As in the [generic descent argument](../../../p05_full32_standalone_117_irreducible_wave_carrier-20261205.md), the two inequivalent 560s occur once each and are exchanged over the quadratic splitting extension. A joint submodule over the original fraction field has to retain neither or both. This is generic joint simplicity with the full connected little group, **not** absolute or charge-only simplicity.

## Actual null reduction

Use the [split PBW coordinates](../scalar_null_117/README.md). Write t²=δ after flat extension with phase units, aᵢ²=1, rᵢ²=t² for the two sets of sixteen orthogonal charges, and yᵢ=i aᵢrᵢ. The yᵢ commute, yᵢ²=t². Put h=Σ yᵢ. The simultaneous signs zᵢ=yᵢ/t have sum H=±12 on X₂ and ±10 on X₃, where Xⱼ means the slices with j or 16−j negatives. Restricting the PBW span of b y_I to the selected sign slices gives exactly F_X. Here b belongs to B=Cl(active)=End(A), dim A=256. Joint sign projectors separate the coefficient vectors: the empty coefficient of b times any one projector is b/65536. This explains why the function model uses the image lattice, not its saturation inside the raw order.

With B coefficients the null fibre is the associated graded of functions filtered by degree in z. Indeed a basis vector first appearing at degree d is multiplied by t^d in the image lattice. The sign monomials have parity under complement, so relations within one parity use powers of δ after homogenizing. Write G for this graded function algebra on the union. At null, rᵢ acts by yᵢ times the invertible operation b ↦ −i parity(b) aᵢ. Thus the joint kernel has coefficient space B times the socle, meaning the simultaneous kernel of multiplication by all yᵢ. This computation does not treat the individual signs as a Spin(9) vector.

| Slice | d=0 | 1 | 2 | 3 | 4 | 5 | Sum of degrees |
|---|---:|---:|---:|---:|---:|---:|---:|
| X₂ |1|16|119|104|0|0|566|
| X₃ |1|16|119|544|440|0|3646|
| union |1|16|120|560|559|104|4692|
| kernel E at null |0|0|1|456|559|104| |

Entries are before multiplying by dim B=65536. Restriction is onto in each filtered degree. The [rank proof and independent audit](AUDIT.md) give exactly G₅ as socle, with no lower contribution. All of G₅ is in the kernel of restriction to either slice. Thus E has the same socle as F₂₃. Its dimension 6,815,744 is **not** the wave count.

## Which active copies transform correctly?

Let L be the transverse spinor of dimension 16. Before relations the PBW layer d with active coefficients is B ⊗ ΛᵈL by using r words. This is an equivariant identification; the invertible active factors in y words must be kept. Right multiplication by h is an **even** Spin(9)-invariant charge intertwiner. Multiplication by h³ maps degree two onto degree five; the kernel is h times degree one, of dimension 16 per B (see audit). Therefore removing the active matrix factor by Hom_B(A,−) gives the top character

    A* ⊗ (Λ²L − L).

This is a difference of characters after including A*. The grading on the source is the exterior-two grading, not an extra parity reversal from the number five. For A_even=44+84 and A_odd=128, Λ²L=36+84, and L has no match. The [graded calculation](graded.log) gives one even and zero odd intertwiners. The central spin element also enforces this parity in the scalar PBW module. The massless little translations add radical labels to active labels, fixing the radical. On this top degree the added terms vanish. Hence the unique ordinary active copy W is stable under the null little group; it descends as the image of the evaluation on the one-dimensional intertwiner space. Counts can be made after splitting.

## The normal map and its limitation

Projection embeds E into F₃ over the DVR, not on the fibre. In these coordinates h²−144δ vanishes on X₂ and equals −44δ on X₃. Thus δF₃ ⊂ E ⊂ F₃. The length of F₃/E is (4692−566−3646)·65536/2 = 15,728,640. Indeed this is the determinant index of F₂₃ in F₂ ⊕ F₃ computed from the filtered bases; projection to F₂ is onto, and ramification doubles lengths. W maps to zero in F₃/δF₃.

Define a new equation lattice and arrow by

    J = {x in F₃ : δx belongs to E and [δx] in E/δE belongs to W},
    D : E → J,   e ↦ e.

Multiplication by δ identifies J/E with W: lift w to E, use its zero reduction in F₃ to get its preimage under δ there. Thus the only nonunit elementary divisors are 256 single δ factors. The kernel at null is W and the first normal to the equation cokernel is an isomorphism. This is an **engineered equation term**, not a measurement of an inherited kinetic operator. For any generically invertible equivariant arrow out of this E with exactly these simple zeros and this kernel, pulling the target back generically gives the same lattice: it lies between E and δ⁻¹E and its image modulo E is prescribed by W.

The radical ideal I at null raises degree on E, so I⁴ E₀=0. As J/E is killed by the radical, I⁵ J₀=0. In the [archived transverse equation submodule](../special/README.md) of the original matched construction the product of labels 3 through 7 is nonzero: [the surviving coefficient](../special/support.log) has exactly those five missing labels. This submodule is a saturated intersection in the original equation term, hence embeds on reduction. Consequently **the new and old equation terms are not even charge-isomorphic on the null fibre**.

This proves neither an origin-free realization (the [branching obstruction](../scalar_bridge/README.md) applies) nor compatibility of an action. The wave is a copy of the ordinary 256 representation, not a marked gauge lift into the archived complex. The ordinary origin count 583 and matched-image defect 329273 refer to different objects. Ordinary +2 versus raw −4 is unchanged; no identification of the new normal with either normalization is used.
