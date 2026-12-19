# Two incoming towers, distinguished by a charge on gauge parameters

This is a classification in a **restricted** category, not a classification
of strict component theories. Work formally at zero momentum in characteristic
zero after complexification. Write T for the power series ring in eleven
momenta, m for its maximal ideal, H for the order on 32 odd charges with
{Q,Q}=2B(p), and J=(Q), containing m in J². Use Spin(11) covariance and
the degree-dependent sign on charges so incoming maps are intertwiners.
Use underlying modules and restore parity with the ordinary top-ghost
parity and physical field parities. Equivariant choices below can be made
on finite jets and lifted successively by reductive splitting (or compact
averaging in the inverse limit). The conclusion is about completed germs,
not polynomial changes of variables on the entire momentum space.

Let M be the field module **after incoming gauge, before equations**.
Assume the positive momentum Tor of the [ordinary metric complex](../../p05_117_origin_ordinary_comparator_20261209/README.md)
and its first symbols. Explicitly, in descending homological degrees

    3: k    2: V    1: V + Λ²V + Σ    0: W = M/mM,

with V the 11-vector, Σ the 32-spinor, no higher Tor. The first terms of
the minimal T differentials are p, p wedge into Λ², then the symmetric
gradient, p wedge and spinor gradient into a copy of
Sym²V + Λ³V + V⊗Σ in W, zero to its complement. No extra Lorentz or
Weyl parameters. These are conditions on actual relations, not on raw
slot counts. The additional condition for the classification is **finite
projective dimension over H**, e.g. a finite exact strict incoming
resolution by unconstrained superfields. It is much stronger than a
finite component list. No outgoing equation or Lagrangian is assumed.

## Result

Remove contractible pairs and allow arbitrary additional H-free field
summands. Up to equivariant change of bases the remaining minimal
incoming resolution has exactly two possibilities:

| charge Σ(parameter) to Λ²(parameter) on Tor₁ | H slots, top ghost first | generic rank in regular units |
|---|---|---:|
| nonzero | 1,32,517,5632 | 5146 |
| zero | 1,32,528,5964 | 5467 |

The first is the [ambient linear gravitational pure-spinor complex](../../p05_117_transverse_restriction_20261212/regular/strict_parent/README.md),
not the selected 117. The second splits into the three-form tower and
a separate metric/spinor presentation **as incoming complexes**. Extra
free summands are not automatically removable in a kinetic problem.
The ordinary nonzero three-form variation by a gravitino selects the
first case if required on the stated symbol subspace: apply it to the
spinor gradient. The resulting three-form p wedge (spinor bilinear
two-form) is nonzero as a stacked symbol. Naturality of the first
differential under each charge forces the same nonzero gauge arrow.
No use is made of physical equations to obtain that implication.

We use the same [finite comparison](../../../../adynkra-11d-finite-koszul-comparison-20260913.md)
and [resolution premise](../../../../adynkra-11d-pure-spinor-finite-comparison-20260912.md)
as the existing minimum. These identify the underlying incoming
T-complex of the reference N, with extra free fields allowed. They do
not transfer strict supersymmetry to a small component complex.
[The canonical charge check](ARROW.md) distinguishes the two cases.

## 1. A short dual module determined by first symbols

Use the [top PBW pairing](../gauge_rigidity/LIFT.md), not a matrix trace.
For a left resolution the H-duals are right modules, and their cohomology
has underlying T-module Ext_T(M,T). The same works with no finite H
resolution assumption. At positive degrees:

    Ext³ = k,     Ext² = 0,     R := Ext¹ has layers V + Σ, Λ²V.

Here the layers are for m, so dim R=98, m²R=0. To see this, dualize
a minimal T-resolution and take the linear differential first. The form
strand is Koszul contraction Λ³ -> Λ² -> V -> k, exact at Λ² and V,
with only constants at the last k. The spinor gradient leaves constants
Σ. The symmetric gradient leaves generators e_j with p_i e_j = -p_j e_i.
All products of two momenta kill these generators by three interchanges;
the linear quotient is Λ²V.

Higher terms cannot change this calculation. In position two remove the
lowest homogeneous part of a cocycle by linear exactness, and iterate;
in position three all positive orders are hit. In position one each of
the listed homogeneous cycles lifts: an error of order d+2 or higher
in position two is a linear cycle at leading order, corrected by a
cochain of order at least d+1. Iterate in the completion. No boundary
can affect constants; at linear order only the displayed first symbol
can contribute. All orders ≥2 in position one are removed by the same
leading-term subtraction. This also computes the multiplication
p_i e_j and the edge map to Tor₁(M,k)* (image V + Σ, kernel Λ²V).
Here and below Tor is over T unless otherwise indicated.

In R, right multiplication by charges must go V -> Σ -> Λ²V,
nontrivially on both arrows. Indeed a charge on a vector can only
land in the spinor, and a nonzero momentum acts on V by a charge
anticommutator. The image from V spans Σ. A return arrow to V would
give a cycle in the radical filtration of this finite length module:
the three spin types are inequivalent and occur once. Also mR is stable
and contains no spinors. Both Hom spaces have multiplicity one by the
Clifford decomposition Σ⊗Σ = sum of Λ^j V, j=0,...,5. Thus R is generated
by V and is unique up to isomorphism: rescale the three spaces in
sequence, with momentum action then fixed by the brackets. A spin and
H map between any two such R's is either zero or an isomorphism.

## 2. Normalize the right complex before adding fields

Write C for the minimal H-resolution of N and P for that of M. Use *
for H-dual. By the [minimum argument](../minimal_tower/README.md),
P has length three. From the right its dual ends in

    P₁* -> P₂* -> P₃*,       ranks 517+e, 32, 1.

The last row has independent linear terms Q. Normalize it to the
canonical row over H: both generate J by Nakayama, and the change
of generators is invertible modulo J. The canonical 517 columns of
C₁* generate the entire kernel of that row because Ext²(N)=0.
Their degree-one terms are independent and the P₁* linear terms span
the same space by the translation-relation argument in the minimum.
Since the kernel is in J times the free module, expressing the P
columns in canonical columns gives full coefficient rank modulo J.
An invertible basis change therefore gives the canonical map plus
zero on an extra right free term F. Put

    L = ker(C₁* -> C₂*),     D = im(C₀* -> C₁*),     L/D = R_N.

Then the only remaining choice of image for P₀* is the kernel of a
surjection

    π : L ⊕ F -> R_M.

The D generators have types Γ₃* of dimensions 1408 and 4224 by
[the cubic character](../minimal_tower/cost.log). Neither occurs in
R_M, so π kills D. Its restriction to L factors through R_N, and is
therefore either onto or zero by section 1. This step is over H, not
an argument from ranks after specialization.

* Onto: subtract lifts from L of the F generators to clear π on F.
  Minimality forces F=0, since otherwise the image of P₀* contains
  free basis vectors. Thus the required image is D.
* Zero: F -> R_M is a minimal free cover by minimality of P, hence
  F has generator V. The required image is L ⊕ ker(F -> R_M).

Any free surjection to the prescribed image is a minimal free cover
plus zero columns: lift a basis of its top, apply Nakayama and clear
the other columns. Zero columns dualize to additional free fields.
All basis changes here are spin equivariant; signs can be suspended
termwise as for C. In the second case the split is literal. In
particular there is no charge arrow across the two summands.

## 3. Count and realize the second possibility

The L cover needs the 5632 canonical D generators plus V lifting the
generators of R_N. They are minimal: the D columns have independent
linear parts (dual to multiplication Σ times Γ₂ onto Γ₃), L lies
in J C₁*, and the V survives in the quotient top. This costs 5643.

The kernel of the right free cover of R_M needs precisely 320+1
generators. The 320 are the linear gamma-traceless relations on V⊗Σ.
To count the quadratics after them, dualize. The surviving duals are
bilinear forms on Σ⊗Σ whose precomposition in the first spinor with
each gamma_i has symmetric part in the eleven translation forms.
Indeed the order is the tensor algebra on Σ through degree two
modulo ker(Sym²Σ -> V), and the first multiplication is gamma trace.
Represent the bilinear by Clifford grades 0 through 5 using charge
conjugation. The symmetric grades are 1,2,5. Multiplication by gamma_i
on either side gives the adjacent grades (use volume duality for 6).
Only grades 0 and 2 pass: a basis blade of grade 1 fails with an
external i, grade 3 with an internal i, grade 4 with an external i,
grade 5 with an external i. Each failure excludes the entire irreducible
by equivariance and multiplicity one. Of these 56 dimensions R keeps
55, so impose one scalar relation.

There are no further generators. Now p_i e_j is antisymmetric in i,j
because the only degree-two output is the 55. In particular e_i p_i=0
(no sum). Right multiply by every charge: e_i times all charges spans
the spinor since gamma_i is invertible in an orthonormal frame. Thus
each p_i kills the spinor. Degree two is spanned by the e_j p_i, so
all words of length three vanish. This proves the claimed 321 and
the total 5643+321=5964.

For existence take those two covers and dualize back. Check exactness
and first symbols over T, where the top pairing identifies the calculation
with ordinary duality. For the L piece split the reference T resolution
into ordinary strands, unit pairs and free fields by the underlying
comparison (equivalently minimize the full free complex and truncate).
Replacing D by all of L in the dual leaves the form relations unchanged
by Koszul exactness, and covers the *whole* metric and spinor parameter
slots, which now cancel as unit pairs. Extra generators only give free
fields over T. For the F piece the quotient R_M is the ordinary dual
metric and spinor cokernel: its T presentation has the symmetric and
spinor gradient transposes as relations by section 1. Any T-free
presentation differs from that minimal one by unit pairs and redundant
relations. Dualizing gives precisely those incoming gradients and free
fields. Thus the two complexes really resolve modules with the required
symbols. No outgoing differential has been constructed for the second.

## Boundary

This does not identify the ambient parent with a smaller strict physical
multiplet. Constrained components of infinite H-projective dimension are
not covered by the dichotomy. The ordinary origin 583, the nonzero-null
256 and the matched-image defect 329273 remain separate. No kinetic
normalization was changed (ordinary +2, raw -4).

## Split realization: check the two fibres separately

Here are the component cancellations in more detail. Work with *right*
arrows, forgetting to T by the top pairing. Remove the reference unit
pairs across positions 3,2,1 first (indices as in P). A pair at 1 -> 2
has zero kernel in its index-1 slot; one at 2 -> 3 does not meet index 1.
A previous unit slot at 0 -> 1 now appears as a free summand of L.
Up to these free slots, the right map at index 1 in the L branch is

    Λ²V ⊕ V ⊕ Σ -> V,    (a,u,s) |-> contraction_p a.

All spaces here have T coefficients. Its kernel is
im(contraction_p:Λ³V -> Λ²V) ⊕ V ⊕ Σ. A T-minimal cover of the first
piece is Λ³V, since the next Koszul relation has positive degree.
A cover of the other pieces and the previous free slots is an identity
there. Any redundant domain slots split off by subtracting lifts.
Transpose back: unit pairs disappear, leaving the exact incoming
p, p wedge, p wedge strand with 165 marked fields. In the F branch
the right free cover F -> R_M minimizes over T to V ⊕ Σ -> R_M.
Its relations are generated minimally by Sym²V and V⊗Σ: the metric
linear rows are independent and generate all orders ≥2, and every
spinor times one momentum is killed. Thus after removing the unit
pairs the transpose is the two gradients, jointly injective over T.
This supplies 66+352 marked fields. Surplus T-free fields in the two
branches are not removed as H modules.

| branch | generic T rank | Tor₁ | Tor₂ | Tor₃ | dim W |
|---|---:|---|---|---|---:|
| L | 5157 · 2³² | Λ²V | V | k | 5157 · 2³² + 45 |
| F | 310 · 2³² | V + Σ | 0 | 0 | 310 · 2³² + 43 |

In both rows higher Tor vanishes. Adding gives the prescribed 98,11,1,
and W of dimension 5467 · 2³² + 88 by Euler, containing the stated
165 + 66 + 352 with the required symbols. W itself is **not** required
to have dimension 583. Its remaining representation is a genuine
complement by the equivariant cancellations, not an assumed virtual
character. This verifies existence as an incoming presentation only.

## Comparison and checks

[Cederwall, section 2](https://arxiv.org/pdf/1001.0112#page=2) uses
the scalar of ghost number three, the differential λ·D and the cubic
coefficient at ghost number zero. It is this minimal **linear incoming**
part that is forced here if the ordinary three-form variation is retained,
up to the stated summands and formal changes of basis. The classification
does not reconstruct nonminimal variables, integration, nonlinear BV
terms, or a strict finite component action. Manifest supersymmetry of
the superspace construction and closure after component reduction are
different issues.

[Integer controls](controls.rs) use the archived split translation
quadrics, eliminate all 517 relations in each vector slot after gamma
trace, and compute rank 968 by fraction-free elimination with overflow
checks. This tests the 56-dimensional quotient independently of the
grade argument. [Output](controls.log) includes a missing-axis test and
metric sign mutations. [The comparison without finite H dimension](UNIVERSAL.md)
explains exactly which direction of the comparison remains.
