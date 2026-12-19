# What a transverse replacement for the incidence tower costs

For [STRICT-DECISION](STRICT-DECISION.md), outcome irreducible holds only for the saturated criterion over rational T, and the same note shows the selected module cannot be ordinary supergravity through zero while every ordinary-vertex model is saturated-reducible.

## A. Contract and results

Use the two separate infinite-rank tests of [PAIR-TOWER](PAIR-TOWER.md).
In the strong test the fields after gauge are torsion-free, locally
finite for algebraic Spin, infinite over rational T in generic rank,
and have no nonzero proper invariant generic subspace. Require a
nonzero regular scalar row and finite invisible K at the field vertex,
as in [DIRAC-WALL](DIRAC-WALL.md). In the example below K=0 and
the vertex is nonempty. No assertion of ordinary classes at zero.

* No lattice change to PAIR-TOWER B3 with that generic module works.
  Even changing the orbit to a regular transverse bivector cannot
  work while keeping either a single geometric simple or finite
  generation over the central coordinates at zero.
* A transverse polynomial replacement with ordinary punctured wave,
  first normal and nonempty visible vertex **does** work for the
  smaller-cardinal test. It fails the strong test by an explicit
  same-rank saturated kernel. Its generic spectral point has the
  desired torus, but the spectrum is not a single orbit up to descent.
* A genuinely transverse five-form can evade the finite-generation
  obstruction only subject to the signed weight condition in B2.
  The general strong test over rational T is still open.

## B1. A first-jet obstruction for the strong test

Let r=p^2, m=(p), V=L/mL. Write Z and W for the two- and five-form
operators. The torus of DIRAC-WALL fixes i_p Z in the ten-vector,
so i_p Z=0 on every geometric spectral orbit. No thickening is
allowed by DIRAC-WALL B1. Torsion-freeness gives the literal
identity on L, not just vanishing of a scalar eigenvalue.

Apply a regular local row l to (i_p Z)u for any section u. The
degree-one part is contraction of the independent momentum variables
with the constant two-form l(Zu)(0). It vanishes, hence that constant
two-form is zero. Thus all Z components send V into K. If H contains
the lift of minus identity of [CENTRAL-PHASE](CENTRAL-PHASE.md)
then p wedge W=0 by the same spectral argument. The linear part now
uses exterior multiplication by every vector, with common kernel
zero on five-forms. Thus all W components also send V into K.
K is stable under every regular endomorphism by precomposing rows.

By DIRAC-WALL B2, X=Res V minus finite error, with X infinite and
admissible. Consequently V/K is infinite, with unbounded second B5
coordinate: bounded second coordinate would leave only finitely many
tails (a2,a3,a4,a5), and every fixed tail forces the common D5 type
(a2,a3,a4,a5,a5) by interlacing. In particular in this branch
L_m cannot be finite over T_m[Z,W]. The reduction modulo m and K
would be spanned by the finitely many generators themselves. Adding
the charges and closing finite Spin spans does not help: the bracket
reorders to at most 2^32 words per generator over T[Z,W]. Equivalently,
at the visible vertex the charges act through an exterior algebra.
There must be infinitely many independent generators even after
allowing that action. This is not merely a large polynomial rank.

Here is a denominator version. Choose a finite Spin span in L
generating on the generic norm shell, as in DIRAC-WALL B1. Take its
ordered words and let J be their T[Z,W]-span inside L. For each
u in L, some nonzero polynomial f(r) has f(r)u in J by localization.
At the origin f is a unit times r^k. So L_m is the union, inside the
generic module, of L_m intersect r^(-k) J_m. There is **no uniform k**:
otherwise L_m is a submodule of a finite module over the Noetherian
ring T_m[Z,W], a contradiction. This is a cost relative to every such
finite core; it does not permit poles in component rows.

There is also a scalar test. For any invariant polynomial A(Z,W)
with zero constant term, A acts as zero on V/K. If it acts generically
as a rational scalar f(r), write f=a/b in lowest terms. On L we
have bA=a by torsion-freeness, hence a(0)=0 since V/K is nonzero.
Thus b(0) is nonzero. More generally every cleared polynomial
relation P(r,A)=0 has P(0,0)=0. In particular an orbit of fixed
nonzero quadratic two-form norm independent of momentum is excluded.

## B2. The remaining stabilizers and the old incidence model

If a strong solution is finite over T_m[Z,W], its generic transverse
five-form must therefore be nonzero. On the connected stabilizer
torus the ten-vector has weights +/-u_1,...,+/-u_5, none zero.
A transverse invariant five-form uses five distinct basis slots.
After canceling opposite slots from the same plane it requires

    +/-u_i +/-u_j +/-u_k = 0   or   sum_i epsilon_i u_i = 0

with distinct planes and epsilon_i = +/-1. A single remaining
weight cannot vanish. This excludes a full maximal torus of Spin(10);
the central lift cannot belong to any component of H.
The finite-generation conclusion does not presume that
every surviving stabilizer has maximal rank.

For the old normalized pair, i_p Z = r^2 q - (r/2)p is generically
nonzero (otherwise q would not be null). Thus changing the lattice,
the parity choice, the equation target or the normal alone cannot
repair B3. Multiplying Z by another nonzero norm polynomial does
not change that conclusion. A transverse repair must change the
generic spectrum itself. For a single geometric simple at a regular
transverse two-form, CENTRAL-PHASE excludes even the unbounded-core
option. These arguments use the strong test, not just absence of
finite-rank subfamilies.

## B3. Explicit repair for the smaller-cardinal test

Take an independent three-form y (165 polynomial variables) and set

    R = T[y],     Z = r i_p y,     W = 0.

Take the left regular PBW Clifford order B over R with the ordinary
vector channel p and tensor channel Z. This is a free T-module of
countable rank, with 2^32 ordered basis words over R. Coefficient
projections separate the entire nonempty field vertex. For non-null p,
contraction maps onto all transverse bivectors with 120-dimensional
kernel. A generic point has five distinct nonzero rotation planes
(distinct squared frequencies), stabilizer a maximal torus of D.
There are varying invariants, not the closed orbit required by the
strong test. Every nonzero generic invariant subspace contains the
independent polynomial multiples of a nonzero vector by powers of
one nonconstant component of Z. Thus no smaller nonzero cardinal
rank occurs. But evaluation at y=0 has proper nonzero kernel (y)B
stable under everything. Its quotient is T-free and the kernel
has the same countable rank as B. Even functions of the central
coordinates provide obstructions: a nonconstant invariant norm
has a proper nonzero ideal over the generic momentum field.

Local indecomposability requires a check because the charges do
not recover all of y at a fixed momentum. A T_m-linear idempotent
commuting with the charges commutes with multiplication by i_p y
by the bracket and cancellation of r. Reduce the commutator modulo
m^2. The coefficient of each independent p_i shows that its
reduction at zero commutes with every y_ijk, since B_m is free
over T_m. It also commutes with left exterior multiplication by
the 32 vertex letters. Thus modulo m it is right multiplication
by an idempotent in the polynomial exterior algebra. Modulo the
nilpotent exterior ideal it is 0 or 1 by connectedness, hence the
same holds before that reduction. Iterate the idempotent or its
complement and use m-adic separation of B_m. No proper local
charge summand exists.

## B4. Actual null sections and first normal

At every nonzero null p=e the central operators vanish. The radical
volume times the active regular module is F tensor F* as in
PAIR-TOWER B2 (ordinary F of dimension 256). The y-linear functions
include e wedge exterior-square of the transverse nine, using the
metric to identify linear polynomials. These are independent, and
null rotations act trivially on them because changing a transverse
lift adds a multiple of e. Their quadratic products contain the 44:
for a skew nine-by-nine matrix A take the traceless part of A A^t.
This is nonzero and equivariant; the independent entries span by
polarization. Pair with the even 44 in F* to retain exactly one
copy of F. This is a subspace in a fixed finite polynomial degree,
not an R-submodule. It is stable under the charges and the full
null little group, including translations.

Transport this inclusion over the punctured cone. It has a local
left inverse as a map of modules on each chart by a nonzero minor.
Let N be its generic intersection in B/rB. The inclusion is unchanged
on the puncture because the quotient there is locally split over
the cone. If Ntilde is its preimage in B use

    D: B -> Ntilde,     b |-> r b.

This is a regular strict equation into an allowed infinite target.
By PAIR-TOWER B1, in the equivalent inclusion into r^(-1) Ntilde
the 256 extra generators have relations r y_i=b_i for lifts b_i
of a wave frame. There are no other relations beyond those of B
by independence modulo r and cancellation. Thus the actual fibre
kernel is the chosen wave, the cokernel has basis y_i, the first
normal is the identity in these frames and there are no punctured
solutions off the cone. This does not prescribe the zero solutions
or assert a regular kinetic pairing.

## C. Checks

[ten_toruswall.rs](ten_toruswall.rs) checks all 165 contraction
coordinates and the 36 off-diagonal and eight diagonal-difference
directions for the quadratic slot. [Log](ten_toruswall.log).
The rank distinction and the commutator proof are algebraic;
the control is not a simulation of an infinite equation target.
