# Four-dimensional controls: free before or after gauge?

**Result.** A single real 4D N=1 unconstrained scalar also admits no proper nonzero real Lorentz-covariant strict quotient free near zero momentum. Yet the familiar abelian vector multiplet and linearized old-minimal supergravity have nonfree gauge quotients there. This separates a property of free quotients from the physical question. It does not imply the same result in every dimension.

## Single real scalar

Take the local momentum ring at zero, algebraic Lorentz covariance, even intertwiners, all four real charges. A free quotient of the rank-16 scalar has free kernel. At non-null momentum, after complexification the charge algebra is Mat₄. Both terms have equal parity halves by an invertible odd charge. Their parity ranks are unchanged at zero. So the only possible proper nonzero kernel ranks are 4, 8 and 12.

At zero the scalar is the regular exterior module on L ⊕ R (the two Weyl spinors), by applying contractions to the even top θ form. The kernel specializes injectively since the quotient is free. This nonzero proper left ideal lies in the augmentation ideal and contains the top exterior degree: the augmentation radical is nilpotent and its common annihilator is that one-dimensional socle. Odd degrees are two copies each of L and R. Reality exchanges them, so the odd kernel dimension must be a multiple of four. Only rank 8 survives. But the even augmentation ideal consists of three scalars and one irreducible four-vector. No four-dimensional invariant subspace in it contains the socle. This rules out rank 8 without assuming preservation of individual θ levels.

Reality matters. A **complex** scalar surjects by the chiral projection onto a free complex chiral term of rank four. In chiral coordinates this is top dotted-coefficient extraction, hence split as a map of momentum modules. This is not a real quotient onto an unconstrained pair of chiral and antichiral fields.

## Superspace controls before imposing any equations

| Actual linear gauge quotient | Nonzero momentum, even + odd | Zero momentum, even + odd |
|---|---:|---:|
| Real vector prepotential | 4 + 4 | 5 + 4 |
| Linearized old minimal with chiral compensator | 12 + 12 | 16 + 16 |

The matrices in [gauge.rs](gauge.rs) complexify the conjugate slots independently. A complexified dimension here counts the original real dimension. Use four odd coordinates, with the dotted two last; B has off-diagonal blocks p and its transpose. Q=∂+Bθ, D=∂−Bθ, after constant phases and Fourier conventions. Thus {Q,Q}=2B, {D,D}=−2B, {Q,D}=0. Chirality uses the kernel of both dotted D's; the image of their product is exactly that kernel by a triangular chiral-coordinate change (conjugate the dotted derivatives by the exponential of the mixed θ bilinear). Its rank is four, and likewise at the opposite chirality.

* Vector: [Martin, §4.5, (4.5.10)](https://arxiv.org/pdf/hep-ph/9709356#page=39). Mod out the scalar by the sum of chiral and antichiral shifts. Their intersection is zero for nonzero p by the mixed D bracket, one constant at p=0. Thus the rank drops from 8 to 7.
* Old minimal: [Gates, Kuzenko and Phillips, (6), (12)](https://arxiv.org/pdf/hep-th/0306288#page=5). Use four real vector superfield components plus a chiral compensator and its conjugate (64+4+4). From the two spinor parameters and their conjugates, take dotted D on the undotted parameter minus undotted D on the dotted one, together with the chiral projection of the antisymmetric spinor divergence and its conjugate. Invertible constant rescalings of the compensator coordinates, including the conventional −1/12 and spinor-square factors, do not affect this image-rank test. The output is embedded in six scalar slots; use 72, **not** 96, as the field dimension. The parameter image has rank 48 away from zero and 40 at zero.

The checks cover zero, two rank-one and two rank-two bispinors. Equivariance and scaling reduce nonzero momenta to these ranks: a common scaling p↦t²p conjugates derivatives by the θ grading and multiplies each derivative by t; independent nonzero rescalings of the output slots preserve the rank. All charge brackets and the even or suspended odd gauge-intertwining identities are tested on all input basis columns, including wrong-sign controls. [Exact results](gauge.log). These are linear off-shell superspace and gauge tests, not checks of a nonlinear action.

## Independent component control and eleven-dimensional comparison

[component.rs](component.rs) uses residual component gauge symbols after algebraic gauge removal. The vector has 4+1 bosonic slots and 4 fermionic slots, with one gradient parameter. Old minimal has 10 metric, four auxiliary vector and two auxiliary scalar slots, and 16 vector-spinor slots. The residual maps are the symmetric gradient and spinor gradient, both of rank four for p≠0 and zero at the origin. A nonzero momentum component supplies explicit left inverses, including in a null frame. The [component counts](component.log) agree.

The eleven-dimensional abelian three-form has the parameter chain of degrees 0 → 1 → 2 → 3, all maps p wedge. This is one gauge stage and **two** gauge-for-gauge stages. The generic ranks are 1,10,45, so the last quotient has rank 120 but fibre dimension 165 at zero. The Koszul sequence is exact at the parameter terms over the polynomial ring and minimal at the origin. The quotient has projective dimension three there. This is a control for the isolated gauge symbol, not an assembled strict 11D supermultiplet.

The [scalar free-quotient theorem](../scalar_bridge/README.md) is therefore not a test for whether a gauge system is legitimate. A new restriction on physical waves needs a separate argument on the actual quotient. These are internal controls, not an external blind review.
