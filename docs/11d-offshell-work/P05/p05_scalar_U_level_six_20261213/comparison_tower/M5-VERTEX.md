# A common-limit test and the cost of adding a five-form

For [STRICT-DECISION](STRICT-DECISION.md), outcome irreducible holds only for the saturated criterion over rational T, and the same note shows the selected module cannot be ordinary supergravity through zero while every ordinary-vertex model is saturated-reducible.

## A. Contract

Use [DIRAC-WALL](DIRAC-WALL.md) A (strong rank over rational T,
finite invisible K, nonzero regular row). Notation is that of
[M5-FLATS](M5-FLATS.md), with V=L/mL the field vertex. No physical
wave or equation-target assumption is needed. With only the weaker
rank test, see B5 instead.

Every orbit in the classification has the following additional test.
At zero the visible spectral support must fit **simultaneously** in
every non-null directional limit. For a module finite at zero over
the central coordinates there must be a common top-dimensional
component. A purely transverse W, or even a mixed W with decomposable
longitudinal A, cannot do this. Thus a finitely generated spectral
model in the window needs a nonzero, nonsimple longitudinal four-form
**as well as** a transverse five-form. This is an obstruction, not
an assumption that every infinite tower is so generated.

## B1. The common component

Let Y be the reduced closure of the generic joint spectral support
in momentum times (Z,W). Its dimension is 11+d, d=45-dim H>0,
by DIRAC-WALL B1. All geometric components have this dimension by
Galois conjugacy. The ideal of Y is the central polynomial annihilator
on L: the geometric generic support is reduced with faithful bundle
on every orbit, and L is torsion-free. For a fixed unit v restrict
to p=t v, discard t=0 components, take the reduced closure and
intersect it with t=0. Denote this limit by Y_v. This operation
is not the unsaturated fibre of Y at zero. Each Y_v has dimension
at most d (possibly empty). Indeed generic t gives the geometric
generic dimension d by rotation and generic norm; a component not
dominating t outside zero cannot meet zero after closure.

Let R0 be the support of V/K over the tensor coordinates (one can
use the zero set of its annihilator for infinite modules). Then

    R0 is contained in the intersection of all Y_v.             (1)

To see this, an equation f on a reduced line closure satisfies
t^a f^b in the pulled-back ideal of Y, for some a>=0 and b>=1.
Apply this identity to any section, then any regular scalar row,
then substitute t v. The row takes values in a domain regular at
zero, so cancel t^a there. At t=0 the operator f(0)^b maps V into
K. This works for scalar extensions by linearity: ordinary rows
separate each finite span in V/K, hence also its scalar extension.
Equivalently one can extend the separating family and intersect
the resulting geometric zero sets. Unit v range over the geometric
quadric; real compact directions also suffice for polynomial
identities. K is stable under every central coordinate.

If L_m is finite over T_m[Z,W], its support there is precisely Y
localized at the vertex of the base, by finiteness and the above
annihilator. Strictly, a polynomial killing all localized sections
already kills all sections after clearing its own unit denominator,
by T-torsion-freeness. By Nakayama, V has the whole central fibre
as support. It is nonempty by DIRAC-WALL B2. Cutting by eleven
equations leaves every component of dimension at least d, by the
height theorem on the affine variety Y. Removing finite K cannot
remove a positive-dimensional component. By (1) every such component
has dimension d and is a component of every Y_v. In particular
the common locus must have dimension at least d. In the absence
of finite generation use (1), not this dimension conclusion.

## B2. Covariant line constraints and pure transverse charges

The no-zero-weight torus implies i_p Z=0 and hence Z acts by
zero on V/K by [TRANSVERSE-TOWER](TRANSVERSE-TOWER.md) B1.
If A=0 identically, the same first-jet argument on i_p W=0
annihilates W there as well. But V/K is infinite and a finitely
generated module on which all coordinates act by zero is finite
dimensional. This treats **every** purely transverse five-form
orbit, regardless of stabilizer rank.

More generally let F(Z,W) be any polynomial Spin-covariant
endomorphism of the eleven-vector. At the generic point F p is
fixed by the stabilizer, whose fixed vector space is precisely
the momentum line. Hence p wedge F p=0. Taking degree two after
applying a row gives, on V/K, v wedge F v=0 for every constant v.
Evaluating at basis vectors and pair sums gives F scalar on the
vector indices (the scalar is an operator on V/K). In particular
at every residual point W0,

    (W0)_(i abcd) (W0)_j^(abcd) is proportional to the metric.   (2)

This test includes mixed W; it is not an identity postulated for a
generic off-shell five-form in isolation.

## B3. If the longitudinal four-form is a single blade

Suppose A=i_p W/r is nonzero decomposable on the geometric generic
orbit. This condition is polynomial after clearing r. On the
punctured line i_v W is therefore decomposable or zero. By (1)
every contraction of W0 has this property (extend by homogeneity
and polynomiality). It follows that W0 is itself decomposable
or zero. Here are details. Choose e with nonzero contraction a,
write W0=e* wedge a + b with e*(e)=1 and i_e b=0. Restrict the
contractions by e+t f to ker e*. Their derivative i_f b lies in
the tangent to the blade cone at a, so has at least three slots
in the four-dimensional covector span of a. This tangent assertion
follows by differentiating an exterior product in the nonzero
Pluecker chart of a. Contract b by all basis vectors in an adapted
basis. Every term of b must have at least four slots in that span:
otherwise deleting one of its in-span slots violates the derivative
test (if there is none, delete any slot). Thus b=a wedge c.

For a nonzero simple W0 on a five-plane P the matrix in (2) has
rank at most five, so it must vanish. Its inner matrix on the
independent five factors is a nonzero constant times the adjugate
of the restricted Gram matrix, by expansion in minors. Hence
the Gram rank is at most three. The five-plane Grassmannian has
dimension 30; radical dimension j>=2 costs j(j+1)/2 dimensions.
Indeed choose an isotropic j-plane (dimension j(11-j)-j(j+1)/2)
then a nondegenerate (5-j)-plane in its orthogonal quotient.
Adding one blade scalar gives dimension at most 28. Thus a
finite central presentation would require d<=28 or dim H>=17.

## B4. No such large H for nonzero simple A and nonzero B

Use the compact minimum representative. The preserved complex
four-plane P of A has j=dim(P intersect conjugate P), 0<=j<=4.
The intersection is the complexification of a real j-plane.
After removing it orthogonally the remaining two conjugate planes
are disjoint. The stabilizer acts on their sum through a subgroup
of U(4-j) (restriction to one plane determines the other), on
the intersection through O(j), and on the real complement through
O(2+j). In the middle factor preservation of the blade forces
determinant one infinitesimally if j<4. Thus for j=0,1,2,3 the
dimension is at most

    j(j-1)/2 + (4-j)^2 - 1 + (j+2)(j+1)/2 = 16,11,10,13.

At j=4 the Lie stabilizer lies in so(4)+so(6). Dimension at least
17 implies projection to so(6) of dimension at least 11. A proper
subalgebra of this size would act faithfully on its orthogonal
complement of dimension at most four: the kernel is an ideal in
the subalgebra and commutes with the complement, hence is an
ideal in the simple so(6). But so(4) has dimension six. Therefore
the projection is full, and so(6) itself occurs as a factor: the
kernel of projection to so(4) is nonzero and projects to an ideal
in so(6). No five-form B on 4+6 is fixed by that factor, since
it uses between one and five slots of the six-space. Contradiction.

For both A=0 and simple A the consequence is the unbounded-core
price of TRANSVERSE-TOWER B1: for any finite T[Z,W]-core spanning
after generic norm localization, no uniform r-power moves all
local sections into the core. This follows by the same Noetherian
submodule argument, not a prohibition on every nonfinite lattice.

## B5. Why adding a commuting five-form to the polynomial example fails

Retain the generic field space of TRANSVERSE-TOWER B3 and the same
action Z=r i_p y, y a polynomial three-form. Even allow redesigned
letters, subject only to commuting with those Z and extracting
them from the bracket. Over the generic momentum field, contraction
maps onto the transverse bivectors. The invariant quadratic norm
q of Z is a nonconstant homogeneous degree-two polynomial in y.
Every proposed letter and additional commuting charge preserves

    q L_generic,     and also sum_(i,j) Z_ij L_generic.

Both are nonzero proper ideals times the PBW basis, of the same
countable rank as the full module. Their intersections with L are
saturated by construction. The second is the kernel of restriction
to i_p y=0 at generic momentum: it sets 45 independent coordinates
to zero and leaves 120 polynomial variables. The old (y) kernel is
still available for a polynomial left-regular bracket with no
derivatives in y; it need not be preserved by arbitrary commuting
operators on the other 120 variables. The displayed smaller ideals
need only centrality. Any nonzero invariant generic subspace still
has infinite dimension by powers of one nonconstant Z component.
Thus the smaller-cardinal test persists but the strong test fails.
The argument also allows independent polynomial spectator variables.
Quotienting the spectrum or changing the Z action is a different task.

In fact for a polynomial covariant added W on the old y-space a
generic transverse B also breaks the torus condition. Fix non-null
p and diagonalize regular Z. In this slice the diagonal parameters
and the independent transverse three-form are an irreducible affine
parameter set up to a regular open. The nonzero weight support of
generic B there is invariant under even signed permutations, by
covariance and invariance of the parameter set. Every nonzero
weight orbit spans the five axes (even sign changes isolate each
coordinate by character averaging, then permute). There is no
zero weight in exterior^5 E. So a nonzero B leaves only a finite
subgroup of the Z torus. This observation uses the polynomial
parameter space and is not needed for the kernel proof.

## C. Checks

The 45/120 split is checked by [ten_toruswall](ten_toruswall.log).
The independent dimension and weight controls are in the M5 audit
index. The line-limit argument applies to the annihilator before
equations; none of these conditions certifies an ordinary wave.
