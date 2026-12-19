# First momentum equation on the 511 descendants

The [top lift](README.md) with its two separate images and no antisymmetric correction on branch 0 does **not** automatically descend. An allowed change to its first lift solves this next projected equation. This is still a first-order test in the single null-line variable t. The layer number counts exterior contractions, not powers of t.

## The second relation missed by just propagating the first

Let V be the transverse 16, U two copies of V at the top and D the exterior contractions. Use the real positive spin metric and extend the resulting identities over the complex numbers. The 511 layer is (V ⊗ U) modulo the trace in branch 1. For each of the 36 Clifford grade-two and 84 grade-three skew products g, write its two-form as Σᵢ<ⱼ gᵢⱼ eᵢ∧eⱼ. Let Jₐ(v) be the sum of these two-forms tensor gv for grade a. Both maps are equivariant.

The actual two-contraction map on Λ²V ⊗ U has **rank 3808**, not 3824. [second.log](second.log) gives a unit lower bound at 32003 and checks the inherited relations. Its preliminary upper bound is superseded by this additional exact calculation. For a unit input the Gram matrix of the four outputs in order (branch 0 grades 2,3; branch 1 grades 2,3) is in [relation.log](relation.log). The null combinations are (0,0,1,1) and (24,−24,1,0). This is a Euclidean Gram of real integral vectors. Since V is irreducible, equivariance extends each zero to the whole 16. The two embeddings are independent since the first has no branch 0 and the second has nonzero branch 0. Thus 32 relations meet the lower bound. The relations can be written

    R(v) = (0, Σᵢ v∧eᵢ ⊗ eᵢ),
    Y(v) = (24(J₂−J₃)v, J₂v).

Indeed R is the image of the first trace under D, proportional to J₂+J₃ by completeness of the skew Clifford basis (or use the dimension just proved). The new relation Y is not that trace.

## Descending the equation

Write L(y∧z,u)=(y,u)z−(z,u)y. Use Fₓ Dᵧ u = (x,y)u + c L(x∧y,u), with c=−1 in branch 0 and 1/15 in branch 1. The change in branch 0 is antisymmetric, preserving the top identity. On degree two define, modulo the first trace,

    Fₓ Dᵧ D_z u = (x,y)D_z u − (x,z)Dᵧ u − c Dₓ L(y∧z,u) + A(x∧y∧z,u).

The free formula satisfies the polarized equation on D_z u by cancellation; [check.log](check.log) tests all 33554432 entries before A. To define A on the relations take minus the first three terms on x tensor a relation. This prescription exists precisely when those terms kill the kernel of exterior multiplication V ⊗ (R+Y) → Λ³V ⊗ U.

* On x ⊗ R(v), the wedge depends on x∧v, injectively on Λ²V (contract the last slot back, giving a nonzero factor 14). The uncorrected expression is −D_v x + Dₓ v modulo the trace. Thus it kills the symmetric kernel.
* On x ⊗ Y(v), already the branch-0 wedge has kernel exactly the scalar. V ⊗ V consists of Clifford grades 0 through 4 with no repeats. [descent.log](descent.log) gives zero squared norm on the scalar and positive squared norms on one representative of each other type. The scalar also wedges to zero in branch 1, since Λ³V contains no V ([character](../transverse.log)). Hence the two wedge images are disjoint. On this scalar relation the contraction and the unscaled L term give 1152 I and −1152 I on branch 0. Precisely c=−1 cancels them. On branch 1 both are multiples of the trace, hence zero in the quotient.

Extend A by zero on an invariant complement to the two wedge images. This gives a transverse solution of the stated equation. It does not impose a preferred off-face action. In particular, 1152 I is a failure of the unadjusted lift, **not** an obstruction to all first jets. The next layer would have to test the relations among three contractions together with allowed choices of this extension. No result here certifies all 32 labels at generic momentum or a kinetic response.
