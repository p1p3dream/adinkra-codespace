# Global polynomial selector theorem for the physical 11D module, v2

## Statement

Let `M_C` be the actual two-constraint ordinary-scalar-source image on the
complex nonzero null cone. On `M_C`, impose

    p^2=0,
    H(p)Q=0,
    Delta_abc=p_[a J_bc]+(1/48)(Gamma_abc C)_ij Q_i Q_j=0.

Here every sign, index variance, and normalization is the one fixed by the
sealed global superspin convention gate. The joint kernel is exactly the
rank-256 physical subbundle with little-group content

    (44+84 | 128).

It is preserved pointwise by the Majorana real structure. This gives explicit
finite global polynomial equations selecting the already constructed
physical on-shell module inside the actual constrained image.

## 1. The equations descend to the image

The mass-shell relation is already imposed in the intrinsic null image
fiber. The total Lorentz generator preserves the covariant constrained image.
Its orbital contribution to `p_[a J_bc]` vanishes because
`p_[a p_b partial_c]=0`, so `Delta` is polynomial and linear over the null
coordinate ring. Right supercharges commute with the even left-`D` image
operator and preserve the source constraints. Therefore `H(p)Q`, `QQ`, and
`Delta` all descend to `M_C`.

The convention gate proves

    12[Delta_abc,Q]=H(p)^T Gamma_abc Q.

Consequently the joint equations are stable under every supercharge. Lorentz
covariance is manifest and was checked through the complete gamma identity,
not inferred from a single favorable component.

## 2. Fixed nonzero null fiber

At `p=2G_1`, `H(p)` has rank 16. The slash equation is therefore exactly the
annihilation condition for the 16 radical supercharges. On its kernel, the 45
independent `Delta` equations split as

    36 corrected transverse Spin9 generators plus 9 null rotations.

The sealed 45 by 45 unit minor and ten-dimensional wedge kernel prove that no
component family is missing. The coefficient `+1/48` makes the quadratic
supercharge term exactly the active-Clifford inner spin correction. Hence,
after active-Clifford Morita reduction, the joint kernel consists of the
Spin9-scalar part of the radical socle.

The exact reduced character has one even Spin9-scalar line there. Its
primitive nonzero image generator is certified, and its active-Clifford orbit
is the previously sealed physical module `(44+84|128)`. There is no second
scalar line that could generate another solution module. Thus the joint
kernel in the full image fiber is exactly that physical module.

The physical module is already proved to lie in both branches of the actual
two-constraint source image. Passing from the constrained image lattice to
its special fiber is not assumed injective. Instead, apply the exact constant
active-Clifford Morita idempotent and Spin9 type-1 projector. The prior
actual-source theorem proves that both constraints vanish on the entire
type-1 source summand over the DVR. Spin9-equivariance of `F` therefore gives
an equality of integral scalar-isotypic image lattices

    (M_Csigma)_type1=M_type1.

The equality remains exact after reduction modulo `s`, so the specialization
kernel has no Morita type-1 component. Every slash-plus-`Delta` solution must
lie in that component. Thus no extra actual-source selector solution can hide
in the possibly noninjective whole-fiber map. The known physical orbit maps
isomorphically, and the actual-source joint kernel is exactly the same
rank-256 module. This argument does not assert whole-fiber injectivity.

## 3. Global and real descent

The complex spin group is transitive on the nonzero null cone. Covariance
transports the fixed-frame kernel equality to every nonzero null momentum.
The stabilizer acts intrinsically because the defining equations include all
36 transverse rotations and all nine null rotations. Therefore the fibers
glue to the already sealed rank-256 physical subbundle.

The equation coefficients use the canonical real gamma and charge data, and
the two actual source branches are separately preserved by the pointwise
Majorana involution. The existing real-descent receipt consequently restricts
to the selected kernel.

## 4. Exact boundary

This theorem provides a finite global polynomial equation selector for the
physical on-shell 11D supergravity representation in the presented actual
constrained image. It does not:

- control the cone origin or its possible Tor contribution;
- give a complete free gauge or prepotential resolution;
- prove a direct-sum decomposition of the full scalar superfield;
- prove off-shell irreducibility;
- construct nonlinear superspace dynamics or derive Einstein's nonlinear
  field equations.

It closes the earlier gap between an abstractly embedded physical socle and
explicit global equations selecting that socle on the nonzero null cone.

## 5. Version correction

The v1 analytic receipt is superseded because its whole-fiber intersection
argument ignored possible failure of specialization injectivity. The separate
base-change repair and independent audit establish the type-1 lattice equality
actually needed for the theorem. No claim of whole-fiber injectivity is made.
