# Scalar returns and a trace that survives nonzero constant terms

These are separate tests under the hypotheses of [FREE-DELETION](FREE-DELETION.md).
The continuous bound of 661 is withdrawn: see [the correction](NO-SPINOR640.md).
Use [LOOPS651](LOOPS651.md) for the charge conventions.

This concerns a free quotient of the ordinary incoming module.
It does not require homogeneity or the additional wave gate.
Use [LOOPS651](LOOPS651.md) up to 651 and its charge conventions below.

## The extra scalar column at 651

From [the inventory](ten_651.log), the multiplicities are

    1  V  55  165  330  462  S  320  1408  4224
    2  1   0    3    3    0  3    1     3     3.

All arrows in this section are vertex arrows. Write Z for the
two-dimensional scalar multiplicity space, P for the three-dimensional
S multiplicity space. Denote the maps P to Z and back by A and B
with tensor factors J(s,a) and s respectively. A is onto by
generation. Let F be the action of f0 on P. For T either 165
or 330 let U_T and W_T be the maps T to S and back on multiplicities.

The three rows in LOOPS651 now have a fourth column (2,1,1).
Their kernel in order V,165,330,1 is (0,1,-1,15). In particular
the V loop vanishes, and the two U_T W_T are nonzero multiples
of BA (as identities of maps, allowing both sides to be zero).
In the gamma-word normalization the ordered contractions on the
four columns are 11,-165,330,1. Consequently

    F = -8 BA,       f0 on Z = -8 AB.

The latter also follows from AF = f0 A and surjectivity. See
[the support check](ten_return651.log), with all four planted changes
detected. In particular it is the **vector** coefficient of the
relation that is zero, not the scalar coefficient.

S to V is onto, so V to S is zero. Since f0 kills the single V
and 320 to V is an isomorphism on multiplicities, the same
two-letter argument as in LOOPS651 implies V to 320 is zero.
Thus V is in the socle. Its functional has depth at least nine
and gives an S functional of depth at least eight killed by F*.
The two projections from this functional to T are nonzero by
the S window: only 165 and 330 can feed S (the scalar contribution
needs care, as explained next).

In fact the scalar source cannot contribute **to this functional**.
A scalar followed by a second letter cannot give a vector by
antisymmetry. Hence the S functional, formed from the V row, kills
im B. The V window gives depth k-1 for k in 11,13,15, and the
[mean bounds](ten_v509.log) strictly between 96 and 112 apply.

## Both pair types have f0 rank at most one

If f0 vanishes on Z then B has image in ker A, hence rank at
most one. On each T the two independent scalar functionals project
injectively by two letters into ker f0* by PAIR-GATE. This proves
the bound there.

Otherwise choose the scalar functional phi spanning im(f0|Z)*,
also in its kernel. Its primitive leading depth can only be 3 or
5. At 11 the five-letter and eleven-letter projections to 4224
would give two independent copies in the intersection of image
and kernel of f0*, by FIVE-SLOT. At 13 use the three-letter and
thirteen-letter projections to 1408. Both are impossible with
multiplicity three. Thus A* phi is a nonzero S functional killed
by F* at depth 2 or 4, independent of the deep one from V. Hence
rank F <= 1. Likewise for each T its projection has depth 1 or 3
and is nonzero by PAIR-GATE. The deep S functional from V gives
one of depth at least seven on each T. These two independent
copies in ker f0* prove the bound.

If F is nonzero, its dual image is thus a line of scalar-derived
S functionals, in im A* by the formula for F. Its projection on
each T is nonzero by PAIR-GATE. Equivalently F U_T is nonzero.
By commutation U_T is injective on the one-dimensional im(f0|T).
But W_T F lands in that image and

    U_T W_T F = const · F² = 0

since F is nilpotent of rank one. Thus W_T F=0. Since im F = im B,
this forbids both nonscalar two-letter products on Z, including
when B=0. The remaining two-letter scalar component is proportional
to AB, and B AB=0 because (BA)²=0 and A is onto. Therefore J³ Z=0
(here J is the exterior augmentation ideal).

Both scalar depths are now at least seven by nine-charge freeness.
This rules out the nonzero f0 case on Z, which required depth 3
or 5. With zero f0 on Z there are two primitive leading forms;
multiplicity one at each possible high depth forces 11 and 13.
Consequently both heads occur, and their two head functionals
are killed by f0*. In addition, the two primitive forms give
two positive-depth copies each of 1408 and 4224 in ker f0* by
the three- and five-slot tests of ONE-SCALAR (distinct depths
for each type). That exhausts both head multiplicities. Thus f0
kills all lifted generators and vanishes, contradicting SPIN12-GATE.

## A general trace constraint and D=660

Suppose m(1)=m(S)=a and there is no V. Identify the two multiplicity
spaces by A, now invertible. Since A intertwines f0 the two constant
blocks are the same matrix F. In the derivative along unit p of
[f,Q_s]=Q_{gamma(p)s}, take S input and scalar output. Write L
for the multiplicity matrix in the diagonal derivative block of f
on S (spin factor gamma(p)), and R for the derivative of the
S-to-scalar charge map (spin factor J(s,gamma(p)u) on input u).
There is no contribution to the scalar output from the derivative
of f, since it could only come from V. The vertex charge can
reach scalars only from S. Thus

    [F,R] - L = -I,      tr L = a.

This uses no hypothesis that F vanishes. The generic Pfaffian
test of PFAFFIAN606 must therefore give absolute numerator 11a.

At 660 the first [row](ten_660.log) has a=4 and no V. The
[direct calculation](ten_pf660.log) and [opposite calculation](ten_pf660_alt.log)
on four copies of 45+120 give absolute numerator 52, not 44.
The independent calculation uses second and third exterior powers
of the transverse vector. The other two 660 rows fail PAIR-GATE
and VECTOR615 respectively. The complete package inventory
[through 660](ten_band.log) includes the possible 660 itself;
none of the surviving rows uses it.

## Intervening sizes

At 652 there is just one scalar, one 165 and at most two of either
head, so VECTOR615 applies. At 657,658 and 659 use FIVE-SLOT,
pair counts, and pair or four-slot counts respectively. The
withdrawn argument does not settle 653.
