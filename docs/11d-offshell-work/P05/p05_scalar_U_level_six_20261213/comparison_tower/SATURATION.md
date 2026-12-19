# Removing Cartan gauge torsion does not give free component fields

Work over the characteristic-zero local momentum ring T at zero, with
q = p², maximal ideal m, fraction field K. The same conclusion holds
after completion. Use the [Cartan restriction](../../p05_full32_cartan_restriction_rank-20261203.md)
B of the eleven-quadric coefficient ring A, *not* the selected 117.
On B_j tensor exterior theta use the actual pure-spinor D, contraction
plus its linear momentum wedge term. Set

    C = coker D²,     Ctf = C / (T-torsion)
        = (B_3 tensor exterior theta tensor T) / sat(im D²).

Here sat means intersection with the generic span. Neither module
imposes the outgoing equation. The ambient field N surjects strictly
onto Ctf, since restriction commutes with charges and torsion is stable.

**Result.** Ctf has generic component rank (4224−462+32−1)·2^32,
is locally free off zero, and is **not free at zero**. Even the part
with even internal parity n = lambda-degree + theta-degree is not free.
The primitive image Plücker coordinates in that part have m-order at
least **4397**. This is a bound on an ideal, not a Betti number.

Consequently there is NO T-free quotient of N with this same generic
kernel: a torsion-free quotient forces the kernel to be saturated and
therefore unique. Adding split free fields cannot stabilize Ctf to a
free module. In particular, if M is this kernel, the inclusion M -> N
cannot both surject on Tor_1 and inject on fibres at zero (the long
exact sequence would give Tor_1(Ctf,k)=0). [UNIVERSAL](UNIVERSAL.md)
does NOT require fibre injection on the whole domain of its comparison.
This does not exclude every constrained kernel, nor decide an action.

## Divisor data

Use [null exhaustion](../../p05_full32_cartan_artinian_null_exhaustion-20261203.md),
[the non-null calculation](../../p05_full32_cartan_artinian_equation_surplus-20261203.md)
and [the orders](../../p05_117_gauge_complex_diagnostic_20261210/adjacent/PROOF.md).
On every nonzero momentum the ghost-0 and ghost-1 cohomologies vanish;
generically ghost 2 also vanishes. At the generic null DVR the cokernel
of D² has 17408 factors of length one and 2560 of length two, total
22528. The proof for that incoming map uses H³ torsion, not a count
of physical waves. Its normal parameter satisfies q = −4δ. The ordinary
+2 component convention is not a different divisor multiplicity.

For clarity, the transverse Smith statement suffices away from zero:
the [frame charts](../../p05_full32_cartan_finite_atlas-20261203.md)
carry p to the common normal form with t=q/2 by an actual Spin
transformation on B and theta, after a local étale root. The normal
matrices are over the one-variable local PID (or complete faithfully
flat extension). Unit operations pull back to unit operations. Thus
the quotient by torsion is free locally there, and off q the ranks are
constant. The same argument identifies the height-one order of the gcd.
The two internal parities split this length equally: choose a charge
whose square is a unit at the generic null point. It exchanges the
parities and anticommutes with D, so induces an isomorphism on torsion.

## The new linear-strand calculation

Write h_j(n) for the dimension of ghost j at zero after taking
cohomology in internal degree n, equivalently Tor_(n−j,n)(B) over the
polynomial spinor ring. In degree 5 the kernel at ghost one in

    Λ⁵Σ -> Σ tensor Λ⁴Σ -> B_2 tensor Λ³Σ

is exactly the first image, dimension 201376. The first arrow is
injective by exterior multiplication back (factor 5). For the upper
bound use compact complexified weight notation. Project a highest
vector of the middle term to the highest spinor coefficient v. This
is injective on highest vectors: in Hom(Σ*,Λ⁴Σ) the vector is killed
by positive generators and is determined by its value on the lowest
covector, cyclic for the raising algebra. Thus on v every simple
raise except the spin node vanishes, and the spin raise squared
vanishes. The outgoing Cartan top coefficient is deletion of the top
slot (only the highest pair can reach the doubled highest weight).
These necessary constraints suffice for an upper bound.

* [B5](saturation.rs) enumerates all dominant possible highest weights,
  reduces the constraints by rows at 65521, and sums kernel caps times
  Weyl dimensions. Removing deletion must spoil the bound.
* [D6](saturation_audit.rs) independently uses even subsets on six
  letters, removes all wedges using the highest slot first, then
  reduces columns at 32003. The last root creates the last pair.
  The D6 half-spin restricts to Σ and its Cartan square restricts
  to B_2: the highest square generates the B5 component of dimension
  462, the whole D6 self-dual six-form. Only this quadratic
  identification is needed. The four nonzero caps give
  32 + 4928 + 41184 + 155232 = 201376.

Each modular rank is a rational lower bound on an integral constraint
matrix; no modular deficiency is promoted. See [B5 log](saturation.log)
and [D6 log](saturation_audit.log). In both minuscule bases each
simple raise along an edge has coefficient one; this is the exterior
spin model with adjacent replacement and last creation, with the
additional wedge reordering signs on Λ⁴Σ.

There is no later linear strand: in a minimal graded resolution a
linear generator at higher index could map only to the preceding
linear strand by degree, and cannot have zero differential by
minimality and exactness. With [quartic vanishing](../../p05_117_order5_vanishing_20261208.md)
and the quadratic presentation, h_1 is precisely 66,352,462 in n=2,3,4.
Indeed h_0 is a single constant; h_2 is zero through 4 and h_3(4)
would be a cubic generator. Read the three dimensions by Euler below.

## A lower bound without a full second-strand calculation

The regular Artinian section gives e(n) = sum_j (−1)^j h_j(n),
with generating polynomial

    (1+z)^16 (1−16z+70z²−112z³+70z⁴−16z⁵+z⁶).

Exterior top and the degree-six socle give h_j(n)=h_(6−j)(22−n).
Summing e through n=8 gives 30152 even and 24288 odd. Each is a
lower bound on the corresponding full sum of h_0−h_1+h_2: the positive
h_4 terms through 8 are matched by h_2 at n>=14 not yet counted;
h_6 contributes nothing there, h_1 ends at 4, and h_3,h_5 enter
negatively. In particular total h_2 >= 54440+879 = **55319**.
The [ambient ideal formula](../../p05_117_origin_raw_gauge_20261209/cartan-spin32-arrow.md)
then gives dim H³(I(0)) >= **55870**, not a selected vertex count.

## Primitive minors, including the kernel correction

Minimize over T by cancelling unit pairs, retaining ghost maps
d0,d1,d2. This preserves the cokernel up to free summands (a cancelled
3 -> 4 pair only removes a free field). The remaining bases count h_j.
A term from n to n' has momentum degree (n'−n)/2: the constant
differential preserves n, each perturbation raises n by two. Choosing
homogeneous constant splittings and expanding the finite triangular
inverse preserves this rule. All remaining entries are in m. Generic
exactness through ghost two gives rank d2 = sum(h_0−h_1+h_2).

For a matrix of generic rank r over this local UFD its r-minors, as a
matrix of compound coefficients, factor as gcd times a primitive image
column times a primitive row. Indeed it has rank one over K; clear
denominators, remove common factors separately, and compare valuations
at every prime divisor. Primitive need not mean unimodular. Orders at
m add on products since the associated graded ring is a domain. The
primitive row for d2 is complementary, up to signs and a unit, to
the primitive image column of d1: ker d2 = im d1 **over K**, and
primitive vectors on the same K-line agree up to a unit. No assertion
of exactness of the specialized complex or structure theorem for an
exact free complex over T is used.

The ghost-two target of d1 ends at n=16: theta is at most 16 after
regular reduction; theta 16 at ghost two is below the socle and theta
15 is dual to a degree-five ideal generator. Thus a d1 column in
n=2,3,4 has degree at most 7,6,6 respectively. Even without splitting
parities, d1 has rank 879 on 880 columns. Any nonzero maximal minor
has degree at most 66·7+352·6+462·6−1=5345 (deliberately loose).
So the primitive image order of d2 is at least
54440−2·22528−5345=4039.

For even n, d0 has a nonzero n=2 component: on 1 this is precisely
the momentum combination of vector quadrics as Koszul classes, nonzero
since these are independent minimal generators among the 66. Thus
one may omit a column of d1 in n=2 and retain full even rank 527
(the generic kernel is the d0 line). Some maximal minor has degree
at most 65·7+462·6=3227. The even d2 minors have order at least
30152 by minimality. Their gcd has order 2·(22528/2)=22528. Hence
the primitive image column has order at least

    30152 − 22528 − 3227 = 4397 > 0.

If Ctf were free, the saturated image would be a direct summand,
giving a unit Plücker coordinate. This contradicts the bound. The
argument concerns strict incoming fields only. It changes none of
the 256 nonzero-null wave states, ordinary 583 comparison, or 329273
matched-image defect. Run sh verify-saturation.sh from this directory.
