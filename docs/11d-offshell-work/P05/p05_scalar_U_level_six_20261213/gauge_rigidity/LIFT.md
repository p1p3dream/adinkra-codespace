# Stronger result: the new kernel need not be projective over the charge algebra

The [first argument](README.md) left open kernels free over momentum but nonprojective over the charge order. **They cannot embed with an injective origin fibre either.** Drop hypothesis 3 of that note entirely. Keep the original ambient field quotient M and its bound polynomial-resolution premise, not just a generic character.

Let f:M→M' be a surjective strict map of fields modulo gauge over the local momentum ring T. Require that the old 583 physical classes at the origin survive by this map. For instance, this is necessary for a further gauge reduction inducing an isomorphism on the ordinary origin cohomology. If

    dim Tor₁ᵀ(M',k) ≤ 98   and   dim Tor₂ᵀ(M',k) ≤ 11,

then **f is an isomorphism**. There is no assumption that M' is built from unconstrained superfields. In particular intertwiners on the parameter tower itself are not required. A free T-resolution, not a free H-resolution, suffices to interpret the two Tor dimensions as physical parameter counts. Arbitrary nonresolving parameter lists cannot be read as Betti numbers.

## Proof of the missing lift

The argument with the linear parts of the differentials in README.md gives N=ker f finite T-free and an injection N/mN → M/mM. Only the Tor₂ bound is needed for T-freeness.

Let τ:H→T take the top ordered PBW coefficient of the 32-generator Clifford order. The map

    H → Hom_T(H,T),    x ↦ (h ↦ τ(hx))

is an isomorphism of left H-modules for (aφ)(h)=φ(ha). Indeed, order rows by word length i and columns by complementary length 32−j. For i<j the entry is zero. For i=j only complementary subsets contribute, each by a sign. A Clifford contraction lowers length by two, so no lower term changes these diagonal blocks. This proves perfection even at the degenerate momentum; no trace pairing, symmetric Frobenius structure or division by p is assumed.

Consequently Ext_H^i(N,H)=Ext_T^i(N,T)=0 for i>0: restrict a projective H-resolution of N to T, where it remains projective, and apply coinduction adjunction term by term. This works also when that H-resolution has infinite length. Thus Hom_H(N,−) takes every surjection with finite H-projective-dimension kernel to a surjection, by dimension shifting.

Apply this to A³→M. Its kernel has the finite H-free resolution A⁰→A¹→A² from the original parent. The inclusion N→M therefore lifts to an H-map N→A³. All these statements may be made in the ungraded category, with the degree-dependent charge signs of the resolution. The original inclusion is even; one may take the even part of the lift.

Now reduce the actual lift at p=0. The algebra is the exterior algebra E on 32 generators, and A³/mA³ is a sum of regular E-modules. If N/mN is nonzero, it has nonzero socle (the elements killed by all generators), by nilpotence of the exterior augmentation ideal. Every such element maps into the socle of the free term, the span of top words. But the map from this term to M/mM kills **all** those words: use the complementary 31-word against Σ eᵢ⊗λᵢu as in README.md. Equivalently, constant-θ cubic coefficients are incoming boundaries. Thus the reduction of N→M cannot be injective. Nakayama finishes the proof.

## Cost of evasion and scope

With the Tor₂ bound alone the same lift kills the entire socle of N/mN. Exactness now gives

    β₁(M') ≥ 98 + dim soc_E(N/mN) ≥ 98 + ceil(rank_T N / 2³²).

For the last inequality, choose linear forms detecting a socle basis, extend linearly, and use coinduction to map N/mN into that many copies of the regular exterior algebra. The resulting map is injective on the socle and therefore injective everywhere. Thus a proper quotient preserving the old vertex classes must create extra first or second parameter homology if its new gauge tower is a resolution. Non-splitting alone is not an escape.

This is rigidity against further quotients of **this** strict ambient field module with the specified marked classes and gauge budget. It does not rule out submodules, new parents, subquotients reached after first restricting the fields, loss of the marked embedding, or different zero-momentum cohomology. It does not identify ambient M with standalone 117, nor infer a physical action from the strict field transformations. The separate nonzero-null 256 and matched-image defect 329273 are unchanged. No strict supersymmetry of an interacting system is claimed.
