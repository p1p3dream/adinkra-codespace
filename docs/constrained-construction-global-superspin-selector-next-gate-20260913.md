# A compact global polynomial selector for the physical image

September14, 01:27 UTC. Proposed next convention/identity gate, not a sealed
operator identity. It does not interrupt the polynomial Weyl-source test.

## Primary reference and convention boundary

Pasqua and Zumino construct a massless super-Poincare constraint using
p squared, slash(p)Q and a corrected Pauli-Lubanski three-form. Their
light-cone reduction relates the last condition to vanishing null rotations
and the supercharge-generated transverse spin. They discuss the eleven-
dimensional supergravity representation. Their Majorana coefficient is1/48,
with normalized antisymmetrization, but their charge and Lorentz conventions
are not automatically ours. See sections I-II of
[Constraints and Superspin for SuperPoincare Algebras in Diverse Dimensions](https://arxiv.org/pdf/hep-th/0404219).

Do not copy that coefficient into this repository without an exact join.
The published representation discussion alone is not a proof about our
nonsemisimple intrinsic image fiber. The test below uses its actual kernel.

## Repository-specific objective

On N_C=M_C/sM_C, construct polynomial operators with joint kernel equal to
the already certified physical subbundle on the nonzero null cone:

    slash(p)Q,
    Delta_abc = p_[a J_bc] + c * (raised Gamma3 coefficient)_ij Q_i Q_j.

The constant c, index raising, signs, and three-form normalization remain
TO BE DERIVED in the actual convention. There are at most32 spinor and165
three-form component operators. The mass-shell relation is already imposed
in N_C. This is an operator circuit on a presented image module, not an
export of all component matrices or their syzygies.

The usefulness is locality. Write total Lorentz J as its orbital part plus
its internal source action. In p_[a J_bc], the orbital derivative coefficient
cancels because p_[a p_b partial_c]=0. The resulting operator is polynomial
and R-linear. Total J preserves the actual constrained image, so this
combination descends even though the internal J alone need not preserve it.
The QQ part also preserves the image. Neither an inverse p squared nor a
chosen complementary null vector belongs in the final formula.

## Exact acceptance conditions

1. Pin the known Q=-alpha(X)d action, its anticommutator and Lorentz-label
   action. The right-Q Clifford form has the opposite sign to the D form.
   Do not reuse a source-D coefficient tensor as a QQ contraction without
   the required raised indices.
2. Derive the QQ commutator directly from
   [Q_i Q_j,Q_k]=2 b_jk Q_i-2 b_ik Q_j, where {Q_i,Q_j}=2b_ij.
   Solve and verify the relative constant against the p-wedge-J commutator.
3. Check covariance, R-linearity, preservation of M_C, and descent modulo s.
   Verify that the joint equations are stable under all supercharges.
4. In the actual null frame, prove slash(p)Q=0 is exactly radical-charge
   annihilation. On that kernel, identify the three-form components with
   all nine null rotations and all36 corrected transverse Spin9 generators,
   with nonzero constant/unit coefficients and no missing component family.
5. Apply active Clifford Morita reduction: their joint kernel is the scalar
   part of the radical socle. The repository's scalar multiplicity is one,
   and its nonzero primitive generator and outgoing identities are already
   certified. Therefore the kernel is exactly the existing physical S_C,
   not merely a module with compatible dimensions.
6. Extend the fixed-frame equality over the complex nonzero null orbit by
   covariance. Track pointwise Majorana reality using the already bound
   real structure. Keep origin-fiber and polynomial-kernel basechange issues
   explicit rather than treating the origin as another null-orbit point.

A small gamma/Clifford convention replay is appropriate if analytic signs
need a numerical certificate. A full ambient matrix or a general symbolic
algebra platform is not a prerequisite. No GPU run for this route has been
launched by this note.

## Scope if successful

This would give explicit finite GLOBAL POLYNOMIAL OPERATOR EQUATIONS selecting
the physical on-shell piece in the presented constrained image, replacing an
abstract existence argument for unspecified equation rows. It would still
not give a complete free gauge/prepotential resolution, eliminate origin
Tor, derive nonlinear Einstein equations, or prove off-shell irreducibility.
It complements the polynomial metric-source retention calculation, rather
than replacing that field-data join with a representation-theory slogan.
