# Boundaries of regular visibility, 14 December 2026

For [STRICT-DECISION](STRICT-DECISION.md), outcome irreducible holds only for the saturated criterion over rational T, and the same note shows the selected module cannot be ordinary supergravity through zero while every ordinary-vertex model is saturated-reducible.

## A. Contract

Change one condition of [STRICT-VISIBLE](STRICT-VISIBLE.md) at a time.
Use T = Q[p₀,...,p₁₀], m = (p), r = p², algebraic Spin covariance,
genuine fields L modulo gauge before equations, torsion-free and of
positive generic rank. Keep an ordinary 256 actual kernel at nonzero
null momentum, and no other punctured solutions. The rank test forbids
charge- and Spin-invariant submodules of intermediate generic rank with
torsion-free quotient. Visibility is either separation of L₀ by regular
component rows or, for ordinary H of dimension 583 at zero, detection
of its complement (K contained in H). K is the common row kernel on
L₀. No implication here replaces detection of non-solutions by
observability of some solutions.

| Single change | Result |
|---|---|
| Arbitrarily many algebraic auxiliaries | Still excluded, with locally finite rational Spin action and actual punctured wave. No claim for topological completions with nonalgebraic orbits. |
| Regular observations replaced by observations with genuine limits | Still excluded. Arbitrary discontinuous assignment at zero instead admits a direct-visibility example, not an ordinary H example. |
| Field-dependent pure gauge in the bracket | Already allowed on the quotient. No escape. |
| Closure only up to equations | Ordinary rank 495 passes the analogous submodule test for the specified maps, not strict closure. |
| Two- and five-form charges | Still excluded for finite modules. For a constant algebra with exactly the original 32 odd labels their commutation follows from Jacobi. |
| Nonlinear transformations | Same obstruction to a qualifying tangent model at an invariant vacuum. Not a theorem on integration of tangent subspaces. |
| Enlarge characteristic-zero constants | Same obstruction in the given Spin/Clifford conventions. Inverting r or retaining just one momentum throws away the vertex. |

## B1. Finiteness can be removed in the algebraic category

Require only T-linearity of charges and a compatible rational algebraic
Spin action (every element belongs to a finite-dimensional Spin space).
No uniform bound on those spaces is needed. In infinite generic rank
take a nonzero field, its finite Spin span, then all ordered square-free
charge words on that span over T. The translation bracket and PBW
give a stable positive **finite** rank submodule. Intersect its fraction
span with L. This remains invariant, is saturated and has intermediate
rank. In particular an infinite number of independent auxiliaries does
not give joint simplicity in this category.

Now suppose generic rank is finite but finite generation is not given,
and suppose the rank test passes. Put A=T_m and use all A-linear
rows on L_m. If at least one is nonzero, their common kernel **on
sections** is saturated, proper and invariant (precompose by any
charge, or translate a row by Spin). Its contraction to L has rank
zero by the test, hence is zero by torsion-freeness. Here one may
use rational group points, dense for the given Spin group, and
local finiteness on L. The generic linear forms therefore span the
dual: otherwise clear denominators on a common null vector. Select
a basis of rows. This embeds L_m into a finite free A-module.
Noetherianity gives finite generation there. This step does not
imply separation of the fibre. Use the assumed visibility now.
The local proof of [INVISIBLE117](INVISIBLE117.md) applies: finite
jets are rational Spin quotients of L and localization does not
change them. Both signs therefore occur generically. The two
polynomial volume kernels in [TWO-KERNELS](TWO-KERNELS.md) already
exist on L, not merely on its completion. This contradicts the test.

### The case of no local rows

Then K=L₀ and visibility requires dim L₀ at most 583. We prove the
opposite inequality dim L₀ >= 65536 using only the nonzero punctured
null fibre, strict algebra, covariance and finite generic rank here.
One cannot infer positive generic rank just by completing at zero:
for example T + x T[1/y] in Frac T with independent coordinates
x,y has m-adic completion equal to the completion of T/(x).
Indeed x T[1/y] is contained in every m-power times the module,
and the quotient by this summand is T/(x).

Instead use R=T/(r) and S=(L/rL)/(R-torsion). This nondegenerate
quadric ring is normal: it is a hypersurface smooth away from the
vertex of codimension ten. Each element of the torsion belongs to
a finite equivariant torsion submodule (take its finite Spin span
and then the R-span). Its support misses the entire punctured cone:
otherwise after scalar extension transitivity on nonzero null
vectors would force full support. Thus S retains the punctured
fibre and b=rank_R S is positive.

At the DVR B=T_(r), b is the residue dimension of L_(r).
Linearly independent residue classes lift to generically independent
vectors: clear a relation and divide out the least r-valuation by
torsion-freeness. Hence b is finite. Choose a finite equivariant
full-rank R-submodule F of S by spanning lifts of a generic basis.
The same torsion argument for S/F gives equality at every height-one
prime. In the common fraction space S is therefore contained in
F**: each element paired with every F* has no height-one pole,
so takes values in R by normality. In particular S is finite by
Noetherianity. Now L₀ surjects onto S/mS, of dimension at least b.

Lift a residue basis at B. These b lifts freely generate each
L_(r)/r^j L_(r) over B/r^j: expand successively modulo r to span,
and reduce a relation modulo r and cancel r repeatedly to prove
independence. The inverse limit is free of rank b over the complete
**null DVR**. No injectivity into the completion is assumed. Charges
act compatibly there. Over its fraction field after splitting the
nonsingular 32-charge algebra is Mat(65536); hence b is a positive
multiple of 65536. This closes the row-free case. It explains why
the infinite-generator extension retains a wave hypothesis which the
finite theorem did not need.

## B2. How regular must observations be?

First, dropping regularity of the *outgoing equations* cannot by
itself affect the proof if regular observations still satisfy the
visibility hypothesis. Conversely a fraction row regular on all
generators already defines a local row. Here is a further weakening
for finite algebraic L. In a polynomial equivariant free cover with
finite generator space, take rows on the fibres killing all relations,
with a common finite limit on each generator as p tends to zero,
equal to the row assigned there. It suffices to have limits on a
dense family of straight lines through zero including generic non-null
directions; allow the full Spin-stable collection of such rows with
common domain of testing, e.g. ordinary continuous real or complex
observations. Require the same visibility using these evaluated rows.

Take a finite stack realizing the common kernel on the fibre. On
a line p=t v, the stack applied to any relation vanishes for t
nonzero. For a relation vanishing at zero divide by t and pass to
the limit. The linear relation part evaluates into the common kernel,
for dense v, hence identically. On a complement the limiting minor
is nonzero, so projection to the kernel coordinates is injective
on the space of relation values for small nonzero t. One may first
cancel redundant generators by a minor invertible at zero. Equivalently
choose a finite Spin complement lifting L₀ in the generator space;
it generates near zero by Nakayama, and the rows restrict to it.
The relation and projection rank statements are algebraic in that
cover, so hold on a generic non-null line (a nonzero minor along
one such line persists generically, taking the maximal relation
rank). These are exactly the two inputs of the visibility lemma.
The top two heights and volume argument are unchanged. No
differentiation of a possibly nonsmooth row was used.

If values at zero may be **reset** rather than continued, use the
non-point module of [WAVE120](WAVE120.md), [EXACT120](EXACT120.md).
Take as observation to the constant Spin space L₀ the identity at
zero and zero elsewhere. Its components separate L₀; the field
and equation family has not changed. This passes only the redefined
direct test. It is discontinuous, not a local operator, has zero
intrinsic kernel at zero, and does not produce an ordinary 583.
For a separately required 583 and arbitrary singular targets this
example gives no classification; see [INTRINSIC98](INTRINSIC98.md).
Keeping an ordinary field jump 88 would independently trigger
[GAUGE-JUMP](GAUGE-JUMP.md).

## B3. What closure really uses

Rigid charge labels are constant. Gauge parameters need not be.
At the linear level the bracket error can be any map with image
in the actual gauge image, even without a chosen polynomial
parameter lift. It suffices that its projection to L vanish
generically, by torsion-freeness. Each charge must descend too.
A stabilizer acting nontrivially on physical tangent fields is
not a zero gauge direction by definition.

For an invariant vacuum with well-defined tangent transformations
preserving linearized gauge, differentiating the bracket of vector
fields vanishing there gives the bracket of their linear parts
(with consistent action convention). For a gauge generator
G(phi) lambda(phi), the term G(0) d lambda is pure gauge;
dG times lambda(0) must also vanish on the quotient, as when
lambda(0)=0. Thus nonlinear interactions alone do not help with
the same linearized requirements. If a stabilizer acts, the vacuum
breaks symmetry, or the equation term survives at first order,
the tangent assumptions must be checked anew. Nonlinear invariant
submanifolds are not T-submodules; the converse integration step
is not proved.

For the genuinely different, equation-dependent bracket see
[EQUATION495](EQUATION495.md). The unchanged ordinary maps give
a counterexample to extending the rank implication to this case.
The difference from pure gauge is already visible at rank 495.

## B4. Extra bosons and the base

For the standard tensorial extension keep translations fixed and
let Z₂,Z₅ commute with each other and all charges. They transform
as forms, not Lorentz scalars. See [Townsend, (41)-(42)](https://arxiv.org/pdf/hep-th/9612121#page=24).
The symmetric spinor square contains just 11+55+462, so no scalar
central term is possible with these labels. On a finite geometric
generic fibre the commuting tensors have finitely many joint
generalized weights. Connected Spin(10) fixes each weight. The
two-form restricts to degrees 2,1 on the ten-vector, the five-form
to degrees 5,4. None has a singlet. All weights are zero. The
commuting operators are simultaneously strictly triangularizable
and have nonzero common kernel. That kernel descends by linear
equations, is invariant, and is saturated on the lattice (quotient
embeds into copies of L). Either it gives intermediate rank or
all Z vanish generically and therefore on L. In the latter case
the original theorem applies. This is **not** a no-go for brane
sectors with independent momenta, broken little group, or an
infinite joint spectrum. It uses finiteness; it is not combined
with B1. Extra symmetries commuting with all charges and z, the
spin centre, preserve both volume kernels when the original
translation bracket is unchanged.

### Why centrality within supertranslations is often automatic

Suppose structure constants are momentum independent, there is
exactly one 32-spinor of odd generators, every generator under
consideration acts T-linearly, and the entire vector channel of
the odd bracket is translation P (no second vector). Work with
operators, so zero generators may be factored out. Odd labels
inject over the constants by Spin covariance and the nonzero
bracket. Use the alternating pairing to identify the bracket
label space Sym² Sigma with sp(Sigma), and denote the bracket
map by F. For z=F(x) from degree i=2 or 5 write
[z,Q(s)]=Q(A_z s). By equivariance and multiplicity one in
End Sigma, A_z is a constant multiple of x in sp(Sigma).
The even-odd-odd Jacobi identity then reads

    [z,F(y)] = F([A_z,y]).

For degree two take y in the vector labels. The left side is zero
by T-linearity, whereas the two-blade commutator rotates vectors
nontrivially and P is faithful. So the multiple vanishes. The
two-form image now commutes with the entire bracket image. For
degree five take y in the two-form **labels**, even if their image
is zero. Again the left side is zero. The commutators with all
two-blades span the five-form type as x varies (ordinary rotations
replace any one blade index). A nonzero multiple would force the
entire five-form image to vanish, making its action zero after all.
This proves the centrality needed above, not centrality under Lorentz.

Even if the rank test also requires invariance under further
T-linear **tensorial** even generators of this constant algebra,
the common tensor kernel still works. Jacobi puts each of their
commutators with a tensor charge in the bracket image. The tensor
charges have zero trace by nilpotence, so the vector component
of this commutator has zero trace too. A constant linear combination
of the p_i times the identity has zero trace only for zero
coefficients. Thus the tensor span is preserved. If the tensors
vanish, the action of an extra generator on the odd labels preserves
the generic symmetric bracket form infinitesimally, hence has trace
zero and fixes the antisymmetric volume. Tensorial means the spin
centre also commutes with it. Thus both volume kernels are invariant.

If arbitrary noncentral enlargement is allowed there is a formal
escape: inside End_T of the ordinary gauge quotient take the graded
Lie algebra generated over T by translations and the ordinary q.
It is finite as a T-module by Noetherianity, covariant, acts
strictly by construction, and includes the nonzero even bracket
defects. These vanish on solutions; so does their generated Lie
ideal since q preserves solutions. The same graph excludes any
intermediate submodule. This tautological extension may require
additional odd operators and momentum-dependent structure constants.
It is not an example for a constant algebra with exactly 32 odd
generators. Other momentum-dependent algebras with fixed odd span
would require their own argument.

Finally the characteristic-zero result is not a rationality trick.
With the same spin data over a larger constant field, the rank proof
can be checked geometrically, but both kernel operators already
descend by the square computation of TWO-KERNELS. Even a further
generic field extension of such a model preserves the two proper
kernel ranks. A model defined only over a momentum field need not
have any vertex. Adjoining a ramified momentum variable and allowing
a *new* lattice with different jets is not just changing constants.

## C. Checks

Sol flagged the vertex-completion gap; the punctured-cone and DVR
replacement was independently checked in turn
01a27593-3155-70f0-8e22-492f90e47498. The algebraic-orbit,
one-row and commuting-tensor cases were checked in turn
01a2758f-c026-77f3-a3a5-be0235cb9773. Sol checked the two Jacobi
steps in 01a27596-f332-77c3-9355-718259ecb501; the further-even
trace argument is separate. The
[integer check](ten_boundary117.rs) covers dimensions, allowed
edges, graph cuts and a negative control. It also enumerates all
two-blade commutators against the one- and five-blades, reaching
11/11 and 462/462 respectively. These checks do not replace the
module-theoretic proofs or replay any physical coefficients.

From this directory use a fresh output directory for the reader:

    out=$(mktemp -d)
    rustc --edition 2021 -O -C overflow-checks=on ten_boundary117.rs -o "$out/check"
    "$out/check" | cmp - ten_boundary117.log
    shasum -a 256 -c boundary117.sha256

See [the literature comparison](VISIBLE-LITERATURE.md) and
[the five prior inputs with revision notes](VISIBLE-120-REVIEW.md).
