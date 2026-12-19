# Incompatible prices for the same package

Continue [SEVEN-H1](SEVEN-H1.md) under [FREE-DELETION](FREE-DELETION.md).
The six remaining lists with the low tight pair of [SEVEN-LEVI](SEVEN-LEVI.md)
are impossible. **14 seven-package supports remain open**.
No pairing on the physical wave or splitting of an ungraded module
by word length is used.

## Two first images and the exact dual line

Use the notation of SEVEN-LEVI. The top is one transverse G3 at
height 14. At 13 the four multiplicities V0 through V3 are

    1, 1, 1+x28, 1+x30,     x29=x28+x30.

Here Vi denotes the gamma-traceless
i-form spinor. Use C for gamma contraction and L for gamma wedge
in projector formulas. D=LC on S tensor G3 has eigenvalues
21,12,5,0 in that order. Elsewhere L,R denote the first images.
The forward L has exactly V2,V3, by SEVEN-LEVI.

That note bounded the length-eleven top reading by one highest
tensor at 3111. Determine the line over the integers. In the mask
basis take the alternating triple with coefficients 2,1,1,-1 at
10368,33408,34848,40968. Lower its spin indices, wedge with the
skew two-spinor of each metric-dual Clifford triple, and complement
the five slots by exterior volume. This is just a construction of
an array; the [integer checker](ten_r03_exact.rs) verifies directly
that its 520 nonzero entries have weight 3111, the simple raises
kill it, and on all 52 nonempty off-Levi masks (D-21)(D-12)
vanishes. Consequently this spans the only possible line. The
occupied-slot tests on 1081 masks give (D-12)(D-5)=0, with neither
factor alone sufficient. Thus **R consists exactly of V1,V2**.
Indeed a slot is the transposed first action tested on all later
words; these span by head generation. See [values](ten_r03_exact.log).
The earlier ten_r3_witness expected deletion of the 21 factor
to break the occupied-slot test. It did not: V0 is missing too.

## Pure dual second images

Both H4=4222 and G4=2222 must occur. Write B(r,s) for the two-form
given by the spin pairing of s with the two-blade acting on r.
For a three-form T, on a null four-plane with ordered basis I and
v in I, evaluate

    (i_v B(r,s) wedge T)(I).

As a function of v tensor I this uses the trace-free hook: wedge
and contraction on v tensor I are both zero. This proves the H4
test. For G4 take B(r,s) wedge T, a five-form dual to a four-form.
Either projection would vanish identically if that type were absent
on the dual two-letter image. As in SEVEN-H1 the two slots are
occupied and deleted with exterior sign.

[Exact reads](ten_g4_dual.log) from [the line](ten_g4_dual.rs):
H4 at plane 30, v index 1, remaining mask 64712 is 192;
G4 at five-mask 271 and remainder 4082 is 128. Both are total
coefficients after addition, not single terms. For 271 the four
creation axes and parity axis contain no paired null axes; the
dual metric contributes 2 per null axis and 1 on parity, up to
a common factor. Only the retained five-mask is used.
Independent missing-type systems with all simple raises already
have full column rank 1552 modulo 65521 for both
[H4](ten_h4_45.log) and [G4](ten_g4_independent.log), without
using the explicit line.

## A forward second image in H4

Identify the forward first map with projection onto V2+V3 by
choosing coordinates on its images. Normalize the returning
derivative F by the differentiated square. The return from
the first layer to the top, contracted against the outer label,
has operator A=(14/15)P2+(49/40)P3 on S tensor G3 by SEVEN-LEVI.
For a highest first-image functional e in V3, pull back the
functional on three labels and the top defined by

    B(u,v,w;z) = 7200 e F(u) X(v) X(w) z.

Extend e equivariantly on the multiplicity space. The last two
letters alternate, and the inner (w,z) slot has only V2,V3.
Polarizing the differentiated square gives

    B(u,v,w;z)+B(v,u,w;z)
      = 7200 [2(u,v)e(w,z) - e(v,A(u,w)z) - e(u,A(v,w)z)].

Here A(u,w) means insert w, contract with u on the spin leg.
With Q=(D-21)(D-12), P2=DQ/560 and P3=-(D-5)Q/1260.
Thus the three terms use 14400, -12 DQ and +7(D-5)Q.
All calculations use the invariant spin pairing, with sign
(-1)^popcount(mask & 10) on complementary masks.

[Exact system](ten_h4_jet.rs): all weight-3331 entries with
v<w, impose the polarized equation, D(D-5)=0 on the inner pair
and the four simple raises. These are necessary linear identities
on the actual pullback; no first derivative on a quotient by its
image is assumed. The 188 columns have rank 188, consistent.
If H4 were absent, the tensor at outer spin mask 6 would be
orthogonal to the whole 4222 highest space on the remaining
slots. Indeed 3331 minus the weight of mask 6 gives 4222.
Use the compact product with equal spin norms; on triples
the parity-containing basis elements have twice the squared
norm of the others, by the split metric. The test vectors are
the flipped H4 path below and its D image. The latter pairing
is nonzero. [Integer back substitution](ten_h4_value.log)
gives 576000/77 with 1203 nonempty rows checked. The V2 control
at mask 2 gives -169344000/11 on 388 variables and 2648 rows.
The second check uses the same equations and is not an independent
model. All Rust readers here have overflow checks enabled.

## Mixed and spare costs

At H4 the paths through the inner spinor and G3 are exactly
V1,V2,V3 once each, by the minuscule rule. The mixed block is
the letter swap from paths 1,2 to 2,3, up to sign. Its
complementary entry tests path 1 into path 3 since swap is its
own inverse. The [highest path](ten_h34_swap.log) at 4222 gives
-2520 at (3,15,13) after swap and (D-21)(D-12)(D-5). Thus the
mixed rank is two. At G4 include V0 as a fourth path.
[Two columns](ten_g4_flip.log), eigenvalues 12 and 5, after
swap and Q have minor 790272 on (1,15,14),(3,13,14), again
rank two. The inputs are checked over the integers after modular
discovery. Q is invertible on the retained paths and kills
the other two.

The spare pair Ann(R)/L and Ann(L)/R has multiplicities
1,0,x28-1,x30 on V0,V1,V2,V3. Use [SPIN-SWAP](SPIN-SWAP.md)
as in [SEVEN-FOUR](SEVEN-FOUR.md). The two enlarged second
images annihilate, and the mixed composition factors through
the quotient between them. The spare kernels modulo the pure
images lift to literal kernels by subtracting inputs from the
first images. On each test type the differentiated transverse
bracket then gives orthogonality for the loop pairing. This
pairing is block diagonal with nonzero scalars on every feeder
by [PF-LOOP](PF-LOOP.md). Thus the two rank gains together
cost at least the total feeding spare multiplicity, even for
mixed kernels. H4 sees all except V0; G4 sees all.

## Contradiction

The height-12 highest-type rows at H4 and G4 are respectively
2+x28+x30+x20 and 2+x29-x20. Descent from G3 adds only one G4
and no H4 since vector times G3 is G2+G4+H3. Hence

    H4: 2+x28+x30+x20 >= 2 mixed + 2 pure + (x28-1+x30)
    G4: 3+x29-x20     >= 2 mixed + 1 dual + x29.

These require x20>=1 and x20<=0. [First](ten_h4_lists.rs)
and [second](ten_g4_lists.rs) column checks cover three lists
each. Use the [remaining ledger](ten_g4_lists.log). No other
top profile is excluded by these inequalities without its own
first-image and capacity checks.

## Separate scalar erratum

In SEVEN-D1 the two entries written s-b in the displayed
capacity tuple should both read **s-b-d**. The preceding raw
column check, the identities u0=u2 and u1+u2=2s, and the vector
exclusion are unchanged. On the surviving scalar lists the
[height-13 column check](ten_104_layer3.log) gives 1+2c+x44
copies of 3311, hence 1+3c+x45, not 1+2c+x45.
Do not use the latter smaller capacity to exclude those lists.
