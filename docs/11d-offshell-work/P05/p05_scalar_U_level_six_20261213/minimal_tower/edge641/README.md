# Size 641: first momentum equation on a pair of extreme spinors

**Result: soluble on the top inputs only.** The top-face argument of [FACE.md](../FACE.md) stops at a real change of behavior. Not only are there enough transverse multiplicities, there is a two-copy choice for which the first polarized charge equation on the top is solvable. This is a jet of a projected equation, not a deformation of the entire module.

## Meaning of this test

Choose the first weight circle and a null momentum line on which the 16 charge labels of first weight −1 have square t times a nondegenerate symmetric form. Normalize that form to the identity. This follows from the vector bracket: each of the two opposite null components pairs only one half of the spinor with itself, and the sum for a non-null vector has rank 32. Use ordinary transposes of the charges for the dual equations; their symmetric bracket is unchanged. Write the action to first order as D(q)+t F(q). On this line D lowers first weight by one and F raises by one, since t has weight −2 in the polynomial identity. On the dual highest face, F(q) vanishes into weight 12 as no such weight occurs. Therefore

    F(q) D(x) + F(x) D(q) = 2 (q,x) I

is necessary on the top inputs. Using a minimal component presentation is harmless for this particular equation: the linearized relations have coefficients in Tor₁ of first weight at most 2, so they involve only field coordinates of first weight at most 4. They cannot affect the top-two-weight first jets. Equivalently, lift the charges to a free minimal cover. The defect of the relations there lands in the incoming image, whose first derivative has no output at these weights. At the origin the physical representation has maximum first weight 4, so M₀* and A* agree in the tested range. We construct D on the chosen graded face. No claim that every filtered realization has this precise two-copy choice is needed.

## Explicit choice

Use S for the transverse 16 with its invariant symmetric form. The 320 generator's highest piece is S. Take real symmetric Clifford matrices gᵢ on S and an invariant eight-form Ω. Put Ψᵢ = gᵢ·Ω, with the induced Lie algebra action on all eight exterior slots. Under Spin(9) these transform as a vector. Set

    T₀(u) = Ω ⊗ u,
    T₁(u) = Σᵢ Ψᵢ ⊗ gᵢu − 24 Ω ⊗ u.

The inputs are the two spinors u. The maps are independent since the vector is nonzero, and its span is orthogonal to Ω by invariance. Their exterior derivatives D(x) are contractions on the first factor only. Both fit inside the same generator, not one generator each. [jet.rs](jet.rs) constructs Ω by the alternating trace of the fourth power of the 9-by-9 two-form matrix of gᵢgⱼ (diagonal zero), then removes its content. It checks all 36 rotations. The [integer log](jet.log) gives

    B(x)=ιₓΩ,    B* B=924 I,
    B* ιₓΨᵢ = 2464 gᵢx,
    Rᵢ(x)=924 ιₓΨᵢ−2464 B(gᵢx),
    R*R=1402469376 (9 I−Γ*Γ),   Γ(eᵢ⊗x)=gᵢx.

Here R(eᵢ⊗x)=Rᵢ(x). These are exact Gram matrices, checked before complexification.

## Joint first derivative

Identify S ⊗ S with matrices; C(X)=Σᵢ gᵢ X gᵢ. Project the derivative of T₁ orthogonally away from the B-image in the first tensor factor and multiply by 924. On an arbitrary X=Σ x⊗u the result is the linear extension of Σᵢ Rᵢ(x)⊗gᵢu. Its Gram is 1402469376 times (81 I−C²): the map x⊗u ↦ Σ eᵢ⊗x⊗gᵢu has squared norm factor 9, and applying Γ to its first two factors gives C. The eigenvalues of C on the Clifford grades 0 through 4 are 9,−7,5,−3,1. Thus the projected derivative has exactly the scalar line as its kernel. The discarded B-component of the derivative of T₁ also vanishes there since (2464/924)·9=24. The derivative of T₀ has independent image and is injective. The combined rank is 256+255=511, not 512.

Define F(q) separately on the two images. On D(x)T₀(u) use T₀((q,x)u). On D(x)T₁(u) use T₁ of

    (q,x)u + ((q,u)x−(x,u)q)/15.

The expression annihilates the scalar relation: sum with x=u over an orthonormal basis. The antisymmetric correction cancels in the polarized equation by direct substitution. One can extend this map by zero on a transverse invariant complement for this projected test. [left.rs](left.rs) uses a second Clifford basis from binary sign matrices, tests all 256 independent grades, all 65536 polarized entries and the scalar kernel, and rejects omitting the trace correction ([log](left.log)).

**Remaining problem.** The next equation acts on the 511 descendants themselves. It involves the map from twice-contracted tensors back to this layer and may involve additional weight-10 vectors of the full dual. Neither its solvability nor any all-32 lift follows from the top equation. No claim about a global kinetic pairing follows.
