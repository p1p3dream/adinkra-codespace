# No finite sum of scalar parents with the ordinary parameter homology

**Theorem.** Work over T, the characteristic-zero momentum polynomial
ring localized at the origin, complexifying real representations. Use
algebraic Spin(11) covariance, and all 32 geometric supercharges with
the translation brackets. Let U be the unconstrained scalar. There is
no equivariant strict quotient M of U^r, for **any finite r**, whose
positive Tor over T with the residue field has the ordinary spin content

    Tor1 = 11 + 55 + 32,   Tor2 = 11,   Tor3 = 1,   higher = 0.

Equivalently one may assume that the field quotient is generated under
the charges and T by finitely many Lorentz scalars: the top theta word
generates U freely over the charge order by a triangular change of basis.
It even suffices to generate the origin fibre by scalars over the exterior
algebra, since equivariant lifts and Nakayama then give such a surjection.
The signs of parity suspensions do not change the ungraded argument.

This is a statement about the actual module after gauge, before equations.
The kernel need only be preserved by the charges. Neither free parameters
over the charge order nor a prescribed origin solution space is assumed.
The Tor premise is essential: a redundant list of parameter names does
not establish it. This is not a no-go for non-scalar generators or other
parameter homology, nor a proof of irreducibility.

## 1. A character identity

Write W=M/mM at the origin. Use doubled orthogonal weights. The generic
nonnull character is S times N for the massive Clifford simple S of
dimension 65536 and a subcharacter N of r copies of S*. The reflection
exchanging the two signs of the line forces equal chiral multiplicities:
the generic character is constant on that line by the free resolution,
and cancellation of S is legitimate in the Laurent character ring.
Thus there are 15 independent package **coordinates**, with no fixed
upper bounds here. As in [the Euler argument](../minimal_tower/COMPONENTS.md),

    W = L(S N) + 1 + 55 + 32,

where L is inverse restriction from Spin(10) to Spin(11) on outer-invariant
characters. The generic point on this line has the generic ranks by
covariance. This uses the T-resolution, not a specialization of a generic
projector.

Define f by [fourteen rows](functional.txt): column one gives the multiplier
of the irreducible multiplicity at the following five coordinates. The
last column is the multiplicity in one U at zero. On all 15 packages
f(L(S N))=0. Of the correction terms only the 55 contributes, with sign
minus. Therefore

    f(W) = -1.                                                    (1)

[Short-root calculation](proof.rs) derives this functional by elimination.
[Independent calculation](identity.rs) uses the other chirality convention,
shifted D5 orbit signs and triangular interlacing instead. It checks the
15 identities, all 14 parent multiplicities, the sign and loss of the 55,
and each single omitted or sign-reversed row ([log](identity.log)).

## 2. The high weights cannot be independently reassigned

Write J=ker(U^r → M), and F=U(0)^r. In the exact sequence of origin
fibres, the discrepancy on the left is Tor1(M), of highest first
weight 2. Thus at heights h≥12 we can use the actual subspace J(0)
of F and its quotient W. Also Tor1(J)=Tor2(M) has first weights ≤2.

Let V be the transverse Spin(9) spinor of dimension 16. Count depth
k=16-h from the top. With i holes among the positive theta variables
and j occupied negative variables, the ambient depth k space is

    F[k] = sum_(i+j=k) Λ^i V ⊗ Λ^j V ⊗ C^r.

At zero momentum the lowering charge X(v) wedges a hole and the raising
charge Y(v) contracts a negative variable, up to the exterior ordering
signs. The top is the trivial transverse representation with colour
space C^r. Put H=J(0)[0] inside C^r and d=r-dim H.

### Three-word injectivity

Use either Z=W with lowering operator X or Z=J(0)^* with lowering
operator Y transposed, indexing the dual by the original heights. For
each there is a transverse-equivariant first normal F_q linear in the
label q and raising height by one, such that for the lowering D,

    D(q) F_q + F_q D(q) = (q,q) I

at the heights used here. Indeed take the minimal free T-cover of M
or J and lift the charge linearly in q. Differentiate its square along
the matching null component of momentum, normalized by the nondegenerate
form on the half spinors. The error in the square factors through the
first relation matrix. That matrix vanishes at zero and its linear term
has output of first weight at most 2+2=4 by the Tor1 bound. Project to
net weight zero and take transverse-equivariant lifts (or average the
linear identity). For the dual transpose the identity for Y. This is
the [high-weight jet](../minimal_tower/edge641/PARENT.md), not a claim
about the low-weight blocks.

Let T_k:Λ^k V ⊗ Z[0] → Z[k] be the ordered D-word map with the first
letter acting last in time, i.e. T_k(q∧u)=D(q)T_(k-1)(u). The maps
T_1,T_2,T_3 are injective. Here is the argument.

* F_q kills the top. F_q T_1(v) is contraction by q: the symmetric
  part follows from the square, the alternating part vanishes since
  Λ²V has no trivial representation.
* F_q T_2(u) equals T_1(ι_q u). For u=q∧v this follows by the
  anticommutator and the preceding step. Hence the difference factors
  through Λ³V in the three labels. But Z[1] contains only copies of V,
  absent from Λ³V. These two contraction identities imply injectivity
  in lengths one and two.
* Similarly F_q T_3(u) minus T_2(ι_q u) factors through Λ⁴V. Project
  equivariantly onto im T_2. The difference disappears because Λ⁴V
  shares no irreducible with Λ²V. If T_3(u)=0, every contraction of u
  vanishes by injectivity of T_2, so u=0. This step does not require
  the unprojected difference to vanish.

In all cases the colour variables are spectators. The [B4 calculation](transverse.rs)
gives Λ²V=36+84, Λ³V=128+432, and the five highest weights of Λ⁴V
are (2222),(4000),(4200),(4222),(4400) in doubled notation.

### Filtration, not a choice of split representatives

Filter each F[k] by **at most j** negative variables. In the associated
graded subspace of J(0), for k≤3 the colour space in every slot equals H.
Proceed by induction. For j=0, X-words on H supply the inclusion,
and injectivity of T_k on W rules out anything else. For j=k, the
projection to that slot maps onto Λ^k V ⊗ H by injectivity on the
indexed dual of J(0): transpose the joint map of all k successive
Y contractions to H. In fact every j>0 slot has colours confined to H:
apply every Y to a vector with highest j and use the previous depth,
since the contractions detect the entire leading term. For i>0 the
reverse inclusion follows by applying all X to the preceding (i-1,j)
slot. These arguments allow graphs mixing different theta degrees.

At k=4 the same induction fixes every interior slot. Only the two end
slots can differ, and each is a sum of Λ⁴V. Consequently W agrees with
d copies of U(0) at heights 16 through 13, and at height 12 the difference
has **no transverse 84**. In spacetime highest weights this fixes every
multiplicity with first coordinate ≥13 and also (12,2,2,2,0): remove
higher first coordinates first, then the height-12 face of each remaining
highest weight is the irreducible with its last four coordinates.
The weight (2,2,2,0) is absent from Λ⁴V.

## 3. Contradiction and scope

Every row of f with zero parent multiplicity is absent from W by
surjectivity at zero. All other rows are fixed by section 2 at d times
their parent values. Their signed sum is

    f(W) = d (3·3 - 4·6 + 1·3 + 2·3 + 2·2 + 2·1) = 0,

contrary to (1). This excludes arbitrary multiplicities of scalar
generators, not just the one-scalar inventory box. No single momentum
was inverted to form a map at zero.

The separate [one-parent inventory check](ordinary.log) allows arbitrary
extra fields but keeps a proper nonempty **generic** subinventory of one
scalar. With the same positive Tor, 952 vectors pass nonnegativity of W;
651 also contain the ordinary 583 spin types. All 952 need at least
429 dimensions in types absent from the scalar at zero. This weaker
finite screen ([source](ordinary.rs)) is not the proof for arbitrary r.

The ordinary 583 origin comparison, 256 states on the nonzero-null orbit
and 329273 matched-image defect remain distinct. No conclusion about
a global action or closure on unreduced component fields follows.
