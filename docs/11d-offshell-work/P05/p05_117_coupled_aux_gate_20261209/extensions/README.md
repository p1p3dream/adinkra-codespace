# Unit auxiliary extensions with nonsplit charges

**Result.** A unit auxiliary equation block splits the underlying
two-term symbol, but does not split the charges. Joint Clifford
extensions can change ordered null ranks. There is nevertheless a
one-sided rank constraint for extensions that retain the true F,S as
subobjects. Nonisotropic radical combinations cannot give rank mixing.

## Exact extension equations

Work on the pinned DVR with the parity-shifted equation module so
D is even and charge equivariant. Suppose the enlarged two-term
complex fits in an equivariant short exact sequence, with true
(F→S) the subcomplex and auxiliary quotient (A→B) an isomorphism U.
These hypotheses are stronger than just finding an invertible minor
in an unspecified enlarged physical symbol.

Use module splittings. The total symbol is [[D,X],[0,U]].
A triangular target-coordinate shear eliminates X, preserving the
subcomplex and auxiliary quotient. The charges remain upper triangular.
Writing α_F(v):A→F and α_S(v):B→S for their odd upper blocks, the
commutation with the diagonalized symbol gives

    α_S(v) U = D α_F(v).

For every pair of charge labels the off-diagonal Clifford relation is

    Q_F(v)α_F(w) + α_F(v)Q_A(w)
      + Q_F(w)α_F(v) + α_F(w)Q_A(v) = 0.

For the even little Lie algebra and mixed brackets impose the same
graded cocycle equation with the actual action on labels. For a change
of split by an even b:A→F, the upper block changes by
Q_F(v)b−bQ_A(v), and its matched equation change is the pushforward
by D and U. The genuine extension class is the resulting joint
cocycle modulo these simultaneous coboundaries. Arbitrary nilpotent
blocks chosen separately for each word are not allowable data.

For every ordered linear combination W of charge words, its two upper
blocks still satisfy α_S(W)U=Dα_F(W), simply because the total symbol
intertwines all words. At null, write qF,qS,qA for the diagonal word
matrices, identifying B with A by U. The total field rank is

    rk(qF) + rk(qA) + rk[ ker(qA) → coker(qF) ],

where the third map is α_F(W) followed by projection. The total
equation rank uses the same formula with S. Its connecting map is
the field connecting map followed by the induced D on the cokernel.
Thus the third rank on S is **never larger** than on F for the
same identified label word. If a Ward comparison requires equal ranks
after opposite transport and the graded reverse word, and those words
can be identified without reordering, a starting surplus of field
rank cannot be repaired by such a one-sided extension. For longer
words without that identification, use the two exact rank formulas
with their own ordered labels; do not apply the same-word inequality
to different words.

For a square-zero null charge the correction factors through homology
of that charge. For a normal radical with q²=ηδ, η a unit, each
regular free module has acyclic null q-complex:
if qx=δy, then qy=ηx by cancellation. Hence the connecting rank is
zero for every such single charge. This uses the regular normal
operator, not a choice to split all charges at once.

## Small signed control

Take a hyperbolic pair e,f with e²=f²=0 and {e,f}=δ. With even/odd
order in both rank-two sheets set

    e_F=E21,  f_F=δE12;  e_A=E12,  f_A=δE21;
    α_e=0, α_f=E12−E21.

The upper Clifford equations hold exactly. Every f coboundary is
divisible by δ, so this is genuinely nonsplit. Null f has rank
zero on each diagonal sheet and rank two on the enlarged field
module. Push the cocycle to an equation extension with D=δI and U=I;
its upper block for f is δα_f and the equation null rank is zero.
The auxiliary equation block remains a unit and the original
crossing is retained, but no perfect opposite Ward comparison can
identify these null f ranks when f is carried into itself up to
a nonzero scalar. For e+f the null complexes are acyclic as above.
The control is not proposed as a physical 117 auxiliary. A nonzero
full auxiliary field quotient already needs dimension at least
65,536 after geometric generic splitting of the full 32-charge
Clifford action; the smallest covariant lattice may require more.

## What Schur elimination does and does not prove

Also suppose a symmetric-in-the-graded-opposite-sense kinetic K
factors through the enlarged symbol by a perfect comparison Φ.
Now impose a *separate* hypothesis: the auxiliary **kinetic** block
K_AA is a unit. In the diagonalized symbol coordinates its effective
kinetic is

    K_eff = (Φ_FF − Φ_FA Φ_AA^-1 Φ_AF) D.

The effective comparison in parentheses is a unit by the determinant
identity for a Schur complement of Φ. The equation unit U alone
does not imply a kinetic unit K_AA. Nor does the above formula alone
produce a Ward intertwiner for the old full off-shell charges.
On the stationary graph a=−C x, C=K_AA^-1 K_AF, the projected
field generator is Q_F−α_F C. Orthogonality of the graph to the
auxiliary coordinate space proves the paired Ward equation for
these projected generators, but they need not satisfy the original
full off-shell Clifford relations unless the graph is preserved
(or the defect is proved to vanish). Since K_AF=Φ_AF D, C is
zero on the actual crossing. There the projected action agrees
with the old Q_F, and no extra kernel comes from a unit K_AA.
Agreement of the ordinary first-normal pairing still requires its
normalization; neither Schur formula fixes its value.

The finite next gate is to bind a covariant auxiliary candidate and
compute the joint cocycle space, modulo simultaneous coboundaries,
using the actual 32 charge and stabilizer matrices on the same F,S
lattices. Then use the connecting ranks with authenticated opposite
order and check the full perfect comparison, not just its kinetic
Schur block. If a starting veto has the prohibited rank direction
for a same-label word, this one-sided extension cannot help:
one must instead change the hypotheses, for example use a coupled
presentation that does not retain the old F,S as simultaneous
equivariant subobjects, or relax the auxiliary unit condition.
No actual 117 cocycle or successful auxiliary completion is proved
by the two-mode control.
