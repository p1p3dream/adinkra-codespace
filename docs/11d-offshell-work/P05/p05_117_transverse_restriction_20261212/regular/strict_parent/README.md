# Can a local supersymmetry projector extract 117?

**No, for the ambient linear pure-spinor field modulo its incoming gauge transformations.** This module is reducible but indecomposable. It admits no nontrivial even projector commuting with the 32 supercharges and regular at the momentum origin. No covariance assumption on the projector is needed. Under the polynomial complex comparison below, deleting the origin does not help: the obstruction also holds on an algebraic open neighborhood of the whole punctured null cone. A splitting along a single trait is different.

## Which object?

Work in characteristic zero. Use the scalar pure-spinor field of the [linear comparison](https://arxiv.org/abs/0912.1814), not the unconstrained scalar superfield and not a truncation of the [interacting BV action](https://arxiv.org/abs/1001.0112). Write T=k[p₀,…,p₁₀], B(p) for the symmetric translation form (Cγ·p), and Γ for the polynomial ring on 32 commuting spinor coordinates λ modulo the eleven λ Cγᵛ λ. No extra Cartan quadrics. With 32 odd θ set

    Aⁱ = T ⊗ Γᵢ ⊗ Λ(θ)
    Qₐ = ∂ₐ + Bₐᵦ θᵦ,     D = Σ λₐ(∂ₐ − Bₐᵦ θᵦ)
    M = A³ / D A².

Here D is the pure-spinor differential, not a spacetime charge. The exterior derivative relations give {Qₐ,Qᵦ}=2Bₐᵦ, {Qₐ,D}=0, D²=−λ B λ=0. Thus the geometric charges act strictly on M. We have **not** imposed D on the field as an equation. M is not H³ and is not itself the selected 117.

The [actual selected construction](../../../p05_full32_standalone_117_punctured_null_review-20261208.md) uses a changed Cartan pullback. On the generic pinned family the raw pair (a,l) maps to [a] in M: incoming boundaries change a by D of a parameter. The outgoing equation is D a in the ideal inside A⁴. If [a]=0 then D a=0, hence the selected class vanishes by generic injectivity. The generic ideal identification in the review gives the same action. This comparison uses neither a selected raw vertex frame nor an injection after specialization. The [selected rank](../../../p05_full32_standalone_117_irreducible_wave_carrier-20261205.md) is 73,400,320. Even a different embedding of that rank cannot be a direct summand here.

## Vertex proof independent of generic characters and physical rank data

Specialize the **cokernel** at p=0 by right exactness. The charges become contractions. Acting on the top θ form identifies Λ(θ) with the regular module of the exterior algebra E on the 32 charges eᵢ. Let J be its augmentation ideal. The relations of M₀ are generated over E by

    r(u) = Σ eᵢ ⊗ λᵢ u,     u ∈ Γ₂.

Indeed D anticommutes with the contractions and the top generates. The top M₀/JM₀ is Γ₃, and its first radical layer is (E₁ ⊗ Γ₃)/im r. In particular the radical is proper and nonzero: the layer has dimension 32·5632−517 = 179707. This proves reducibility even on that fibre.

Let P be an even E-endomorphism. Its action P₃ on the top must preserve the relations by 1 ⊗ P₃ on the first layer. The [exact coordinate check](vertex.log) gives two linear forms x,y with x injective and y injective modulo x through target degree three. In particular r is injective. Thus there is a unique P₂ with

    P₃(z u) = z P₂(u)     for every linear z.

Descent: given the intertwining in degrees j+1,j, evaluate P_(j+1)(xyv) in two ways for v ∈ Γ_(j−1). Then x Pⱼ(yv) = y Pⱼ(xv). Reducing modulo x forces Pⱼ(xv) to be divisible by x. Write it uniquely as x P_(j−1)(v). Comparing x Pⱼ(zv) with z Pⱼ(xv) and cancelling x proves intertwining for every z. Apply this for j=2,1. Since Γ₀=k and Γ is generated in degree one, P₃ is scalar.

An idempotent acts by 0 or 1 on the top. In the first case it raises the radical filtration, so its 33rd power vanishes. In the second case apply that argument to its complement. Hence M₀ is indecomposable. Over the vertex local ring a direct summand with zero fibre vanishes by Nakayama, so the same dichotomy holds there. This argument does not require flatness of M.

## Why even deleting zero does not produce such a projector

For this extension and the generic census use the [finite Koszul comparison](../../../../../adynkra-11d-finite-koszul-comparison-20260913.md) with its [resolution premise](../../../../../adynkra-11d-pure-spinor-finite-comparison-20260912.md). Only the underlying T-complex is compared. In the [ordinary comparator](../../../p05_117_origin_ordinary_comparator_20261209/README.md), the initial p-wedge sequence is exact at its parameters by Koszul exactness, and the symmetric gradient and spinor gradient are injective over T. Thus H⁰,H¹,H² vanish over T, giving a free resolution

    0 → A⁰ → A¹ → A² → A³ → M → 0.

Put R=T_(p), the local ring at the vertex. At a prime of height h the depth of M is at least h−3 by this resolution. Let Z be the closed complement in Spec R of an open containing every nonvertex prime on p²=0. Each component of Z has dimension at most one: if not already on the quadric, one equation p² cuts its dimension by at most one and its intersection can contain only the closed point. Thus h≥10 on Z. In particular depth there is at least seven. The local cohomology groups in degrees zero and one with support in Z vanish. Hence sections of M on the open extend uniquely across Z.

Apply this to images of generators. Relations, charge commutation and idempotence all extend by uniqueness. A charge projector on that open must therefore be zero or identity. For a global open in momentum space this first decides the generic projector. M is torsion-free: off the vertex the same free resolution reduces by unit cancellations to a free cokernel locally, by the ordinary comparison (see [audit](AUDIT.md)); at the vertex positive depth excludes point-supported torsion. Thus a generically trivial projector is trivial everywhere. This argument is for algebraic maps on an open in momentum space, not maps defined only on the divisor, on a formal normal slice, or up to homotopy.

## Generic count, without specializing a projector

Over a geometric generic non-null momentum the stabilizer is Spin(10). Let L be the sum of its two half-spinors and V the 10-vector. The eleven quadrics transform as 1+V, with no linear syzygies by [direct ranks](vertex.log). Therefore the alternating coefficient character is

    Y = Γ₃ − Γ₂ + Γ₁ − Γ₀ = Sym³L − Sym²L − V L + V,    dim Y = 5146.

Each θ factor is the charge Clifford regular module: ordered distinct charge words on the top form have complementary contraction terms with unit coefficients and terms of higher θ-degree. The top is rotation invariant. The regular module is S ⊗ S* with the left charge action on S; after removing its spin implementer the multiplicity character is S* ⊗ Y. The Fock character of S* is the exterior algebra of a half-spinor of dimension 16 (trivial determinant). Opposite polarizations give the same character. Degree signs on Q can be conjugated by θ parity.

* Generic rank of M: 5146·2³² = 22,101,901,705,216. This is not a free rank claim at zero.
* [Two character algorithms](AUDIT.md) find exactly **43 copies each** of the two geometric multiplicity types with doubled highest weights (3,3,1,1,±1), each of dimension 560. Their total contribution including charges is 3,156,213,760. These are not 43 physical multiplets or the 25 coordinates of a protected slice.
* The generic 117 isotype is proper and nonzero. Its kernel description by the corrected little-group Casimir descends: the non-null orthogonal complement, its Lie algebra and the inverse translation form defining the Clifford spin implementer are rational, and the two conjugates have the same eigenvalue. Intersect that kernel with M in its generic fibre. Clearing denominators gives a nonzero proper charge-stable submodule, not a regular projector. Even without rotations, reducibility follows since a homogeneous cyclic charge span over the fraction field has dimension at most 2³².

This rules out a **split extraction** from this parent, not nonsplit constraints, other gauge presentations, or a strict construction in general. The [locality result](../locality/README.md) for a complex up to homotopy is compatible with it. The 256 nonzero-null polarizations, 583 ordinary vertex field classes and 329273 matched-image defect remain distinct. No equation normalization changes (ordinary +2 versus raw −4), selected raw origin spectrum, or global action are inferred.
