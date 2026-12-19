# Thirty-two odd directions: momentum-dependent even extensions

For [STRICT-DECISION](STRICT-DECISION.md), outcome irreducible holds only for the saturated criterion over rational T, and the same note shows the selected module cannot be ordinary supergravity through zero while every ordinary-vertex model is saturated-reducible.

## A. Contract

This strengthens section B4 of [BOUNDARY117](BOUNDARY117.md).
Retain finite torsion-free L, strict algebra on the actual gauge
quotient, full Spin covariance and either visibility condition of
[STRICT-VISIBLE](STRICT-VISIBLE.md). We test invariant saturated
subfamilies of intermediate generic rank over rational T. Write

    F(s,t) = {Q(s),Q(t)},     b(s,t) I = ordinary translation bracket.

Require the vector channel of F to give precisely the translations,
as in B4. Allow the other two channels to be arbitrary even
operators, not assumed to commute. More generally it suffices that
**the unique little-group singlet in the bracket labels** have
exactly its ordinary scalar value at the geometric generic point.
In particular transverse vector corrections are harmless under this
weaker condition. All generators other than the spacetime symmetry
itself act T-linearly. Require

    [F(s,t),Q(u)] is in the span of the same 32 Q

over the generic momentum field. If further tensorial even generators
are included in the invariant-submodule test, require their commutators
with Q to be in the same span too. No constancy, polynomiality or
degree bound on these expansion coefficients is needed. Q and the
actual operators on L are regular as before.

**Conclusion:** either a nonzero bracket correction already gives a
proper saturated subfamily of intermediate rank over rational T,
or the correction vanishes and the usual visibility obstruction
applies. In particular closure with only new even channels does
not evade that obstruction under these hypotheses.

## B. Proof

Pass to a geometric generic p with r=p² nonzero. The 32 labels
are S=U+U* for the two chiral 16s of Spin(10). The products are

    Sym² U = 10 + 126+,       Sym² U* = 10 + 126-,
    exterior² U = exterior² U* = 120  (isomorphism of types),
    U x U* = 1 + 45 + 210.

The only singlet in Sym² S is the contraction in U x U*. It comes
from the longitudinal vector in the Spin(11) vector component:
the two-form branches to 45+10 and the five-form to 252+210.
Consequently **ordinary matrix trace**, divided by the generic
dimension of L, gives tr(F)/dim L = b. This uses the singlet
normalization and trace invariance, not a positivity assumption.
The form b is nonsingular. Thus Q is injective on labels (a zero
Q would give a radical vector).

For any allowed even operator E including F(x,y), write
[E,Q(s)]=Q(A_E s). Trace the Jacobi identity

    [E,F(s,t)] = F(A_E s,t) + F(s,A_E t).

It follows that A_E is skew for b. The map (x,y) -> A_F(x,y)
(where the subscript means A applied to the operator F(x,y))
is Spin(10)-equivariant by uniqueness. Its range is in so(b),
of type exterior² S = 120 + 120 + 1 + 45 + 210. Thus it vanishes
on each same-chirality symmetric square. On the mixed input q in U,
alpha in U* it preserves both chiral blocks: the off-diagonal parts
of so(b) have type 120, absent in U x U*.

Now the odd Jacobi identity on q,t in U and alpha in U* says

    A_{F(q,alpha)} t + A_{F(t,alpha)} q = 0,

since A_{F(q,t)} is zero. Accordingly this is an equivariant map
exterior² U -> Hom(U*,U) = U tensor U. The 120 occurs once there,
so

    A_{F(q,alpha)} t = c (alpha(q) t - alpha(t) q).

Sum over dual bases q_i, alpha^i. The bracket sum is a scalar
operator by the singlet hypothesis, hence its commutator with
all Q is zero. The right side is 15 c t. Thus c=0. Skewness
makes the dual block zero too. This establishes that the entire
bracket image commutes with Q, and hence with itself, **without**
assuming a momentum-independent Lie algebra.

### Descent and additional even symmetries

Put Z=F-b I. These operators commute. The finite set of generalized
joint weights is fixed pointwise by connected Spin(10); a weight
pulled back to the labels is an invariant functional on Sym² S.
It vanishes on the singlet because Z does, so it is zero. Thus the
Z are commuting nilpotents with nonzero common kernel. Since A_E
is skew, the same Jacobi identity gives [E,Z(s,t)] as a sum of Z
values. Hence their common kernel is invariant even under all
additional E under consideration.

This common kernel is defined by rational polynomial equations
on L. If any correction is nonzero, the kernel has intermediate
generic rank and is saturated since the quotient embeds into a
finite sum of copies of L. Otherwise torsion-freeness removes every
correction on L, not only generically. Apply the two volume kernels
of STRICT-VISIBLE. Additional tensorial E commute with the spin
centre, and act on the antisymmetrized volume by tr(A_E)=0, so
both kernels are still invariant.

### Why the ordinary example is not a contradiction

In [EQUATION495](EQUATION495.md) the bracket on the 175 bosons is
already ordinary modulo gauge. The traces of an odd anticommutator
on bosons and fermions agree by cyclicity of rectangular products.
On a singlet label normalized to b=1 they must therefore both equal
175. A scalar identity on the 320 fermions would have trace 320.
The equation-dependent bracket necessarily changes the singlet.
This argument does not require deciding whether its Lie closure
also adds odd directions.

## C. Reproduction

[ten_jacobi32.rs](ten_jacobi32.rs) constructs both sets of sixteen
weights and all symmetric, alternating and mixed products. It
multiplies the characters by the D5 Weyl denominator (1,920 signed
permutations), takes the strictly dominant shifted terms and
checks the full resulting labels in doubled coordinates. The
contraction factor 15 is checked in all 256 entries. See
[the exact log](ten_jacobi32.log).

    out=$(mktemp -d)
    rustc --edition 2021 -O -C overflow-checks=on ten_jacobi32.rs -o "$out/check"
    "$out/check" | cmp - ten_jacobi32.log
    shasum -a 256 -c jacobi32.sha256

Sol turn 01a2759a-138f-77f3-9699-95898d0bff48 independently checked
the generic Jacobi proof for the exact vector-channel hypothesis.
The singlet-only weakening and the 175 versus 320 trace comparison
are separate deductions here, not claims of additional peer review.

This does not cover algebras with new odd directions, an altered
longitudinal singlet, or non-T-linear spacetime generators acting
as internal operators. The proof uses finite generic dimension.
