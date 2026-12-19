# The 65536-copy window: upper heights

Use [FREE-40000](FREE-40000.md) throughout. This is a window on
the rank of the **discarded free quotient**, not the physical
wave count. At dim X <= 65536 (rank at most 2^32), heights >=17
are already impossible. At 15 the only remaining top is one S.
At 16 it is one scalar and the next layer is (1+c)S, c=1 or 2
before the [third-layer price](V-PRICE.md). No claim on m=13,14
is made here.

[Branch ledger](ten_peaks65537.log), [generator](ten_peaks65537.rs).
As before use doubled coordinates, G_j = j-forms, H_j = traceless
hook 4,2,...,2 with j nonzero coordinates, S=1111, Z=3111 and
Vi the gamma-traceless spinor i-forms. Work on actual layers;
heights are counted from zero, not from the local top.

## No Z at 15 for a top at 15 or a scalar at 16

If Z occurs there is one copy paid by 78 with a 77 tail. At 15
as top the remaining species is S; at 16 the scalar is single
by [SEVEN-D1](SEVEN-D1.md), its two first images need two S
in the next layer, so x77>=2. Use the Z and dual Z in this layer.
All opposite letters kill these since there is no map S times Z
to a scalar. On the scalar case this is a spare as in
[FORM-TOPS](FORM-TOPS.md); its hook projections need no correction,
since pure two-letter words from the scalar have only G2,G3.
Thus the first-channel inequalities apply to the four hooks,
with no mixed cost on them.

**Dual H2,H3 are mandatory.** Both the Z top reading and the Z
in the first annihilator use only exterior length 12, with heads
3111 and 3333. Indeed opposite slots vanish by anticommutation,
off-Levi raises from 15 reach 17 which is absent, and therefore
the head lies in the common raising kernel as in SEVEN-D1.
Test an occupied slot at each hook separately. In Alt12 S times
the vector-spinor use all weight columns of the given head, with
four simple raises and gamma trace zero. A missing hook would
annihilate the tensor there on every marked letter. Test just
e_i times an exterior blade I containing that null axis and
not its mate, |I|=2 or 3. Its wedge and trace vanish. Pair the
vector component with the mate of i and the two spinors through
the antisymmetric gamma blade, deleting the occupied letter with
its exterior sign. These are necessary equations, not an assertion
that the orbit list is minimal.

[Nullspace-first test](ten_z15_hooks.rs) at 65521, [results](ten_z15_hooks.log),
dir 1 only: nullity zero for both hooks on both heads. Per-blade
reordering multiplies the whole test row by a unit. [Full stack](ten_z15_full.rs)
at 1009 instead reverses the columns and raising rows, uses literal
signed permutations of each blade and counts the deletion sign
from the other end. [Ranks](ten_z15_full.log) go from 1232 to 1240
of 1240 and 124 to 127 of 127 in each case. These nonzero minors
suffice over characteristic zero. H4 is not inferred from its
individual rank.

H3 and H4 each have one slot. Hence forward misses H3. The
H3-H4 edge on Z puts the dual H4 kernel in the annihilator of
the full forward H3 kernel, so dual uses H4 too; forward misses
both. The -3 slice of Z has dimension eight and the only possible
-4 outputs are H1 and H2 with slice dimensions one and seven.
Both are needed by [the seven derivatives](EIGHT-SUPPORT.md).
To justify the scalar-top variant, Q has first transverse label
coordinate -1, so its boundaries at 15 come from the scalar at
16 and have coordinate -1, not -3. The joint raising identity
on Q-homology with seven ordered derivatives is therefore literal
after projecting to Z at -3. The prescribed wedge times the input
has coordinate -7-3=-10. Against that Z reading joint raising
uses length 12 only; the preceding source word can have just
five letters (each shifts by exactly one in absolute step) and
head coordinate at most three, hence bound eight.
This rules out a kernel on the slice. No isotropic acyclicity
assumption is used.

[Enumeration](ten_z15_cases.rs), [counts](ten_z15_cases.log), modes
0 and 1 for the top and scalar cases. Vary every key 42..77 on
top of the mandatory tails. Lower keys do not enter these tests.
Cut 1 is H2 below two, cut 2 is H1 below one. Cut 4 has G2 below
the three scalar pure and mixed slots. In mode 0 the G2-G3 edge
has all x77 feeders on both ends, so their capacities must sum
to at least 2 x77 (cut 3). The last 30 strings (cut 5) have only
Z on top and one copy each in G2,G3,G4. Propagate the forward
H4 miss into G4 by the edge and tight G4 loop, then to G3,G2.
Only G1,H1,H2 remain. [The cubic test](SIX-GRID.md) has independent
columns 0,4,5 in that order, by [exact elimination](ten_z15_profile.rs)
on the 3111 graph, [pivots](ten_z15_profile.log). Impossible.
The earlier prices and margin drafts stopped on false expectations
that the edge sum alone sufficed and that a vector top would not
add an H3. Neither draft supplies a bound.

## Height 16, non-scalar tops

The correction Delta has only S and Z available.
For maximum G2, [SEVEN-MARKED](SEVEN-MARKED.md) applies directly:
V2 is tight, and the argument allows lower vector and scalar tops.
With G3 there is no G2 (42944+19392+5280 is too large) and no Z
correction. V3 and V2 are tight with only G3 feeding them. The V3
loop and V3-V2 edge give the same kernels, complementary across
the two sides. A short dual line is impossible by the triple
vanishing of [FORM-TOPS](FORM-TOPS.md). Thus **every** G3 line
is short forward. Its S projection vanishes by the G3 trace
argument there: the top return is used before projection, so
other top species do not change the argument. The full G3
multiplicity is therefore in K0. Crossed orthogonality on V0-V1
forces every dual V1 miss to have zero G3 part. Only vectors
also feed V1; a pure dual vector miss leaves only S, with zero
second image by [SEVEN-HEAD](SEVEN-HEAD.md), impossible above
the head. Thus dual uses all V1 and no forward Z is left.

For vectors plus scalars only, let t be the vector count and d
the scalar count. Both sides need t Z, so the correction needs
at least t Z. Only t=1 with one 78 is affordable. Put c=x77.
At 15 we have (d+c)S + 2Z. By [SEVEN-FOUR](SEVEN-FOUR.md)
dual first images use (d+1)S + Z, and forward needs at least
d S + Z, so c>=d+1. In B=(G2,G3,H2,H3) the sum of capacities
is at least 2(d+c)+8 by that note. Apply its argument, not
its old restricted list of key columns. Add the vector descent
of the top to the height-14 highest rows, in particular one
extra G2. H3 has two slots, both spent: one dual pure, one
mixed since the joint raising onto S* times the top is onto,
and the forward Z is present. H2 likewise spends two.

[Complete vector census](ten_vector_ledger.rs), [output](ten_vector_ledger.log):
enumerate d through the cap on 104, c through the cap on 77,
all remaining keys 42..76 with repetition, omitting lower keys
which affect none of these rows. Of these relaxed strings 14627
fail the B sum. In 18 others H2 has surplus but d=0,c=1. The
sole S at 15 is spent on the dual. Thus the forward S relation
on the vector is literal: the tuple (gamma_i s)_i is killed.
Multiplication by another letter gives a nonzero relation in
each of G2,G3 on this vector: take the skew parts of
gamma_i gamma_I, |I|=2 with i outside I for G2 and |I|=3 with i
inside I for G3. They are respectively a three-blade and a
two-blade, nonzero. Each target occurs just once in the two-letter
domain. This leaves at most H2 among B, contrary to the
two-channel forward return in SEVEN-FOUR.

### The remaining 9216 strings: alternating triples

Both hooks are absent forward. Fix the vector input summand.
Both G2 and G3 are required on it by the same return; the third
image factors through the quotient of V times Alt3 S by all
letters times the H2,H3 relations. This quotient has no weight
3111. Indeed pair an arbitrary triple functional against each
extra letter and a vector times a k-blade (k=2,3) inserted as
two spinors. It kills the hooks iff it factors through wedge
and metric contraction on the vector times k-blade. Give each
letter its own unrestricted coefficients on both outputs.
[Alternating blade construction](ten_vector_alt.rs) sums signed
permutations and eliminates H3 first at 1009.
[Clifford construction](ten_vector_cliff.rs) uses twice the
ordered product corrected by the paired metric contractions,
with H2 first at 65521. [First ranks](ten_vector_alt.log) and
[second ranks](ten_vector_cliff.log) agree: at weight 3111 all
59 columns (32 triple and 27 auxiliary) are independent on 104
rows. A single hook leaves 4 or 9 residual dimensions mod the
respective primes. At 1111 both give residual one, not used as
a characteristic-zero lower bound. The initial ten_vector_cube
draft is invalid: it grouped paired axes without their shuffle
sign, falsely killing the 1111 control. Use only the two
antisymmetrized readers.

Every spinorial Spin(9) type other than S has highest weight
dominating 3111 in the same root coset: its first coordinate is at
least 3 and the others at least 1, all odd. The saturated weight
set therefore contains 3111. Thus only S can survive in the triple quotient. Fix
a real anisotropic label of norm square one with Spin(7) stabilizer. The two copies of
21, one each in G2 and G3, are cycles since S has none. The
first-jet homotopy makes them boundaries. Their preimages
are killed by every raising letter: commute it through the
unit charge and use injection on the whole top. But the joint
raising kernel at 15 has only one Z and otherwise S, hence just
one 21: S=1+7+8 and Z=1+7+8+8+21+35+48. The two independent 21s cannot both be hit. This uses
only the marked vector descendants; no splitting by word length
or independence from the scalar images is required.

