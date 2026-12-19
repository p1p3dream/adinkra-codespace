# A spare three-form cannot supply the required spinor

Continue [SEVEN-THIRD](SEVEN-THIRD.md). This excludes the two
remaining seven-package supports starting 77 under the same strict
free-deletion hypotheses. **Ten supports remain**. All dual layers
here and in the preceding third-layer calculation are actual vector
space duals, with perfect evaluation, not postulated kinetic forms.

## Both supports force the same first images

Use [SEVEN-HEADLINES](SEVEN-HEADLINES.md) with Wj of height 15-j.
W0 is t spinors S. Write Uj for the transpose image on multiplicities
of the forward map into the j-blade Gj and Dj for the indexed dual
kernel there. Both lie in the dual top multiplicity. Put
a_j=dim Uj, b_j=dim Dj; u_j is the first-layer capacity.
Use [the columns](ten_77_bounds.log) and [their identities](ten_77_bounds.rs).

The 1-2 transfer gives D1 inside U2. The dual 2 is full. Thus

    2t = u1+u2 >= a_1+t-b_1+a_2+t >= 2t+a_1.

Hence U1=0. Similarly D0 lies in U1. The off-Levi F4 test
(index 4 in [the exact lifts](ten_levi_lift.log)) places U4 in D0:
both 3111 solutions kill occupied grade 0 and there is no 3333
solution. Thus X4 is absent, **even with a 46**. THREE-KERNELS
forces full forward 0,2,3. The F023 row, as in SEVEN-HEADLINES,
now forces t=1 with nonzero 3333 reading, R1 absent and R4 full.
R3 is full by the D3 test. Since u0+u1=2t and both sides use 0,
u1=0. Write a=x45. We obtain

    L=023, R=0234, x44=1+a-x46,
    Ann(R)/L = (a-x46-1) G3 + x46 G4,

and the perfect dual spare quotient. These formulas use zero
for absent packages. In particular the spare total is e=a-1.

## Two low prices

At W2, counting the S and Z=3111 descended from W0, the respective
capacities are 3+a+delta and 3+a-delta for delta=x29-x30-x28.
On S the costs are 3 mixed, 1 pure dual, and e spare. The mixed
minor and dual scalar-branch argument are [SPIN-SWAP](SPIN-SWAP.md).
On Z the costs are 2 mixed, 1 pure dual, 1 pure forward and e spare.
Here and below the spare gains are modulo the actual respective
pure images; both gains together cost at least e by [the mixed
derivative argument](SEVEN-SPARE-LIFT.md), with nonzero loops
for each feeding species by PF-LOOP. Each G3 and G4 feeds each
of S and Z. The mixed composite factors through the annihilator
quotient after both gains. These are lower bounds, not hypotheses
that the different maps have independently chosen images.

Here is the Z verification. Use ordered slots (outer letter, inner
letter, top spinor). At weight 3111, solve the simple raises and
the gamma sandwich eigenvalue on the last pair. The four paths
through 1,2,3,4 occur once each. Modular discovery is followed by
literal integer substitution. In the compact mask product the
[swap Gram](ten_flip77_z.log) has minor -4704 on 2,3 against 2,3;
see [source](ten_flip77_z.rs). The [dual evaluation](ten_z77_dual.rs)
uses the D1 coefficient at 3333, deletes the two occupied letters
in order with exterior signs, and contracts with those paths. The
[read at mask 32232](ten_z77_dual.log) is (0,2,-2,0).
In particular the dual grade-3 first image really feeds Z.

Normalize X(v)z on the top as ((v,z),v wedge z) in G0 plus
Alt2 S=G2+G3. The scalar copy is killed by all X since X(q)q
is its scalar multiple and X(q) squares to zero. Hence X(u)X(v)z
alternates in all three entries. For the normalized derivative H,
the top return is

    H(q)X(v)z = (v,z)q + (q,v)z - (q,z)v.

Indeed it has the required value at v=q, and the three possible
coefficients are unique by the independent 023 profile columns
of THREE-KERNELS. Project H(q)X(u)X(v)z back onto the two blade
copies, along an equivariant complement. At u=q the square
identity gives precisely contraction of q wedge v wedge z by q.
The difference from contraction on arbitrary u alternates in
all four slots. [Alt4 S](../compensator/transverse.log) has
neither 36 nor 84, so the difference is zero. Joint contraction
is injective on Alt3 S, so both its 3111 and 3311 survive. The
grade-3 path feeds the 3111: in its alternating tensor only
paths 2,3 occur, and orthogonality after swap to path 1 reads
-7x-21y=0, so neither can be absent. No pure S occurs.

Both costs are a+3. Thus delta=0, with both bounds tight.
This excludes [77,46,45,44,29,20,9] since x29>0.

## [77,45,44,30,29,28,20]: no spare is already impossible

The singlet multiplicity in W3 is a-1=e: the height-12 row is
a-1+delta on this support; the only possible parent is the
absent height-14 vector. In fact at least one singlet is required.
For u* on the grade-2 or grade-3 part of L, extended into W1*,

    X^t(b) Y^t(c) Y^t(a') u* = Y^t(c) Y^t(a') X^t(b) u*.

Couple the antisymmetric pair c,a' to u* invariantly. On the
right the two resulting paths span Hom(S,Alt2 S tensor S)
before applying the pure dual second map: X on the top is
nonzero into each blade and these are precisely the two
multiplicity-one summands. One composition is nonzero by the
pure dual S read. The left side factors through a singlet in
W3*. This excludes e=0 without any additional rank sum.

## Positive spare: a single high projection suffices

Only G3 spares remain. At S and Z the forward and dual spare
kernels are exact annihilators by tightness. They agree across
the two slots by the nonzero S-Z edge, using both directions
of the mixed derivative. The dual spare map into Z modulo the old
pure image is injective. Otherwise subtract a grade-3 R copy
to kill that slot literally (its Z map is onto by the -2 read
and tightness). This stays in Ann(L), hence killed by opposite
letters. The [hole bound](SEVEN-LEVI.md) forbids the miss:
128/84 > 5 times 4/21, so it cannot reach length eleven.
Thus **every nonzero dual spare must use S even modulo the old
image**. All forward spares miss both low slots modulo the old
image. Choose a section killing Z literally by subtracting L3
as above. S is already literally zero.

Consequently on the forward section only V2=3311 and V3=3331
remain. Project H(q)X(q) back to the section modulo L: X(q)H(q)
lands in L. The G3 diagonal and distance-two rows of SEVEN-LEVI,
columns (45,-7)/140 and (60,4)/105, give coefficients 14/15
and 49/40 times identity. In particular the V3 map is injective
on the e copies. The old pure image has no V3. On S tensor W1
only the G3 and G4 grades reach V3. The R*4 input has nonzero
mixed composite to the L3 path, by the off-diagonal -3 in
[the two-path swap](ten_77_v3.log), [source](ten_77_v3.rs).
All Ann(R) inputs have zero mixed composite. Thus X(R*4) is
one independent V3 beyond the e spare images; any spare
functional extends across these e+1 channels killing X(R*4).
On the remaining R*3 input no value needs to be specified.

In particular transposed X on a chosen W2* V3 copy gives a tuple
in the V3 path of S tensor G3, whose G3 functional f lies in
Ann(L) and projects to a nonzero dual spare. This is an entire
path by equivariance. Positive off-Levi roots kill the chosen
W2* copy: the target at indexed height 15 is S, and
Hom(9 tensor V3,S)=Hom(V3,9 tensor S)=0. This does not assert
absence of V3 in 9 tensor V3.

Pull f back to the head as in SEVEN-LEVI. At 14 it is killed
by opposite letters and by height-two raises. Only length 11
with head height 3 is possible. At 13 the chosen copy has no
two-negative term (the first negative reaches f). Raising its
one-negative term imposes the **V3-only** wedge test on f:
axis zero at the highest 3111 and 3333 needs head coordinate
-5 to cancel from the all-positive part, which is impossible.
No V2 condition on this same lift is assumed.

* [Projector](ten_77_high.rs), [log](ten_77_high.log): use only
  the F3 run, applying (D-21)(D-12)(D-5) to the wedge tuples
  where D is gamma wedge after contraction. Rank 1771/1772
  modulo 65521 bounds nullity above by one, with 3333 exhausted.
* [Independent frame](ten_77_frame.rs), [log](ten_77_frame.log):
  instead require membership in the gamma wedge of all spinorial
  two-forms, the complement of V3. Including auxiliary columns
  gives 3139/3140 modulo 1009. The projection of this nullspace
  onto the original variables contains every admissible tensor.
* The [existing integer line](ten_r03_exact.log) passes the
  stronger F2,F3 condition, so spans the possible solutions.
  Its occupied-slot polynomial (D-12)(D-5) vanishes on all
  1081 masks. This excludes the S eigenvalue 21. Thus the
  dual G3 functional f has **no S image**: any such image would
  read on further words by generation, hence on the occupied slot.

This contradicts the mandatory reduced S image of that very
functional. [Column and receipt checks](ten_77_ledger.rs) and
[remaining list](ten_77_ledger.log). An unused singlet test
on a spare did not force a second singlet. The preliminary
ten_77_finish count omitted one x45; ten_77_close omitted the
-46 term in a singlet row outside the singlet application.
Neither preliminary ledger is used.
