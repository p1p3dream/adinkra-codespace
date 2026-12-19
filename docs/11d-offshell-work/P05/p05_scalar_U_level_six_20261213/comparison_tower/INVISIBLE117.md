# Regular gauge equations versus strict irreducibility in eleven momenta

Use the linear, finite, characteristic-zero setting after complexification.
An invariant subfamily below is a charge- and Spin-stable polynomial
submodule of intermediate generic rank with torsion-free quotient.
We do not require an invariant direct complement. For the germ version
replace polynomial by regular at the origin. There is **no** assumption
about orders, parameter Tor, a superfield head, homogeneity, or the
module being free.

**Two conclusions.**

1. A finite field module modulo gauge with nonzero generic rank,
   covariant under Spin(11), on which all 32 brackets close strictly
   before equations, cannot be irreducible over rational T in this sense if its
   literal zero-momentum field cohomology under regular component
   equations has dimension below 935. In particular this holds for
   the [ordinary 583](../../p05_117_origin_ordinary_comparator_20261209/README.md).
   Both parities of massive little-group multiplicities are compulsory.
2. With the [actual 117 generic inventory](../../p05_full32_standalone_117_irreducible_wave_carrier-20261205.md)
   there must be at least **66,781** independent zero-momentum field
   classes invisible to **every** regular gauge-invariant component
   row. In particular no choice of a raw gauge presentation with that
   inventory and regular component equations realizes the ordinary
   583 at zero. This is a lower bound, not the measured dimension of
   any selected raw presentation.

Here a regular component equation takes values in a finite free
momentum module and is gauge-invariant before evaluation. Further
identities on these equations are allowed. For clarity, a system of
polynomial matrices between unrestricted component fields, including
a gauge and gauge-for-gauge complex of arbitrary length, satisfies
this requirement. A map only to a nonfree equation quotient, tested
by tensoring that quotient at zero rather than evaluating component
rows, need not. No wave or action assumption substitutes for this
distinction.

## A visibility lemma

Let M be the actual field module modulo incoming gauges over the local
ring T of the eleven momenta at zero, or its completion. Work with
equivariant polynomial modules or equivariant finite jets. For a
polynomial module localize and complete for this proof; generic ranks
are unchanged. Let P0=M/mM and choose a minimal free cover
P=T tensor P0 -> M with kernel G contained in m P. Equivariant
choices exist over the completion: lift the finite generator space
through the successive jet surjections by reductivity. Define

    K = intersection of ker(l mod m) in P0,  l in Hom_T(M,T).

This is Spin-stable. Choose finitely many such rows realizing K;
choose a Spin complement A to K in P0. Compose their stack B with
the cover. On A it has a square minor of size dim A nonzero modulo m.
Consequently:

* Projection to T tensor K injects G. Indeed if the K coordinate
  vanishes, the remaining coordinates are killed by an invertible
  block of B. More precisely, **every** element of ker B is on a
  graph over its K coordinate, obtained by solving just these rows.
  This holds after any substitution through the origin since the
  minor stays a unit. In particular on a fixed non-null line the
  **image** of G in the specialized cover injects by projection,
  whether or not G commutes with base change as a submodule.
  Projection is equivariant for the line's Spin(10), even though
  the rows used to prove injectivity need not be equivariant.
* The linear part of every relation lies in momentum tensor K:
  multiply by B, use its constant term on the linear part, and
  use that the relation has zero constant term.

By right exactness P0 is the actual specialized field space modulo
the image of specialized gauges for any presentation of M. If the
outgoing equations are regular component rows, their zero-momentum
kernel on P0 contains K. This proof concerns the specialization of
the **equations**, not the specialization of a sheaf of solutions.

## Top two slices

Use doubled orthogonal coordinates. At general non-null momentum
the charges generate the full matrix algebra on the 65536-dimensional
simple U; the field fibre is U tensor X for a Spin(10) multiplicity
space X. A generic line suffices by covariance (equivalently use a
direction with independent generic entries before rotating). This
argument uses a line with a formal parameter, not substitution at a
fixed non-small momentum into a power series. The Spin(10) action on
U is the exterior algebra on a half-spinor: the opposite half acts
by contractions, and there is no character twist. The top two
first-height spaces of U are one line at 8 and the two eight-dimensional
half-spinors at 7 by the eight positive and eight negative modes.

Set n=max first coordinate of X and m=n+8. Suppose that **X has
nothing at n-1**. In particular this holds if X uses just one
parity of Spin(10) highest weights, since roots shift by even
coordinates. If K has no height >= m-1, the graph lemma implies that
all heights >= m-1 of P0 have precisely the generic torus characters.
In fact the gauge image there has to be zero, since it injects
into K on the line. Thus P0 stops at m, its top T0 is nonzero and
its next space U1 has dimension exactly 16 dim T0. Use the torus
of the fixed Spin(10), of full rank in Spin(11); this is also a
height decomposition of the vertex with transverse Spin(9).

Lift the 32 charges equivariantly to P, by lifting their action on
the generators as above. Each bracket defect takes values in G.
At zero we have exactly exterior anticommutation. At first order,
in the projection to the top, the bracket identities are literal
by the second part of the graph lemma. No strict lift through
the gauge resolution is being assumed.

Write X0(s),Y0(t) for the height-lowering and raising halves of the
vertex charges, labeled by the transverse spinor S of dimension 16.
Assemble

    L: S tensor T0 -> U1,     R: U1 -> S* tensor T0

from lowering and raising, using the spinor metric to identify
S* with S. Then R L=0 since Y0 kills T0. For each of the nine
transverse derivatives the top-to-top mixed bracket is

    R'_i L + R L'_i = g_i tensor 1

up to a common nonzero normalization, with g_i the nine Clifford
gammas. Indeed those derivatives preserve the height of a letter,
so the other order through height m+1 vanishes. The bracket
constants are the ordinary vector bilinears: the same-half
brackets are the two null coordinates times nondegenerate spinor
metrics, and the mixed transverse bracket is Clifford multiplication.
See [the transverse jet](../compensator/TRANSVERSE-JET.md).

For A0=ker L, each (g_i tensor 1) A0 lies in im R. But

    dim im R <= dim U1 - rank L = dim A0.

Thus all these images coincide with im R. Pairwise products of
gammas stabilize A0 and generate End(S) by the even Clifford
algebra in nine dimensions. Hence A0=S tensor B0 for some B0 in
T0. For a unit s the lowering map X0(s) is injective on T0:
differentiate its square in the corresponding longitudinal
direction and use the top projection, since its derivative raises
by one and kills T0. Thus B0=0. Now R=0, impossible since the
other longitudinal derivative of Y(s)^2 on T0 factors through
Y0(s):U1 -> T0 and gives a nonzero scalar identity.

So either X has the adjacent height or K reaches at least n+7.
In the latter case K contains a whole Spin(11) type of that height
or higher. The least dimension at height >= 7 is 935, as checked
below. This proves the parity requirement if the zero kernel is
smaller. When it is the ordinary metric, three-form and gravitino,
the maximum doubled height is four (the metric).

## The polynomial subfamilies

Both parities give actual intermediate subobjects. Let z be the
central Spin element -1. It anticommutes with every charge by
covariance. Let W be their complete 32-fold antisymmetrized product
in an oriented basis. It is invariant, anticommutes with every
charge and has square c (p^2)^16 with c nonzero, by the Clifford
determinant (the invariant determinant has degree 32). Fix a square
root of c. The two polynomial kernels

    ker( z W - sqrt(c) (p^2)^8 ),   ker( z W + sqrt(c) (p^2)^8 )

on a torsion-free M are saturated and invariant. More generally take
their generic kernels and intersect back in M, including any torsion.
For an equivariant polynomial family these are polynomial modules.
Generically the normalized volume acts on U by chirality up to a
fixed sign. The central element on U is chirality up to sign as
well, by the exterior model. The product therefore reads just
the central sign on X up to a simultaneous interchange. This is
+1 on integral weights and -1 on spinorial weights. Both subfamilies
have strictly intermediate rank. The charges act on them before
imposing any kinetic equation. Taking inverse images in the raw
fields retains the incoming gauge and gives the indicated quotient
as a module.

This is not an integral projector: the normalized expression has
a denominator. Saturation is not a claim of a vector-bundle
inclusion on all fibres, of simplicity in a homotopy category, or
that removing either part preserves the dynamics.

## A larger obstruction on 117

For the paired D5 labels (3,3,1,1,+1) and (3,3,1,1,-1) the generic
field top has height 11. Its Spin(8) character is the two 56s:
take the first-coordinate extreme of each 560. As a virtual
restriction from Spin(9) this is Z-S, with Z=3111 and S=1111,
because the restriction of Z contains also the two 8s. The next
height 10 is the restriction of S tensor (Z-S). This has coefficient
-1 at the scalar, by Schur's lemma. Restriction to Spin(8) is
injective on characters by equal rank.

A vertex height space is an actual Spin(9) module, even if higher
heights are present. Thus the graph lemma forces K to have weights
**at each** of heights 11 and 10: absence at just one would identify
that vertex slice with a virtual character having a negative
coefficient. A single Spin(11) irrep cannot cover both parities.
The minimum dimensions at these two heights are 64064 and 2717,
respectively, giving 66781.

For the dimension minima, fix the first coordinate a and parity
epsilon. The remaining dominant coordinates lie in the simplex
a >= b >= c >= d >= e >= epsilon. The logarithm of the Weyl
dimension is concave there, a sum of logarithms of positive affine
functions. It attains a minimum at a vertex, where all coordinates
are a or epsilon. Along each such ray dimension is nondecreasing
in a by the positive-root factors. The [integer check](ten_invisible117.rs)
and [log](ten_invisible117.log) evaluate all five vertices at
7,8,10,11 and verify both branch computations. In particular this
argument does not presume that changing one orthogonal coordinate
alone always increases dimension.

## Interpretation for the selected object

This is a no-go for the literal ordinary vertex under the stated
regular equation convention, including alternative finite gauge
presentations. Not even a single high origin mode can be removed
by adding more regular gauge-invariant rows if it is in K. It is
not a computation of the intrinsic kernel of E/mE -> S/mS for
two reflexive terms. In particular composition with an inclusion
of S into a free module need not be injective on the closed fibre.
The [329273 defect](../../p05_117_origin_basechange_20261209/README.md),
the ordinary 583 and the nonzero-null 256 remain distinct.
The generic 117 simplicity over the original pinned field is
consistent with the obstruction: it is precisely the hypothesis
of an ordinary regular vertex that fails. For the ordinary incoming
parent a separate [mixed reduction](GLOBAL731.md) preserves the
wave, without identifying that parent with 117.
