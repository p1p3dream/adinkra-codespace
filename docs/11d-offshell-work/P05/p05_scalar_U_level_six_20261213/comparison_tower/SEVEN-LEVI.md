# An off-Levi head bound for three- and four-form tops

Continue [SEVEN-MARKED](SEVEN-MARKED.md) in the ungraded
[free deletion](FREE-DELETION.md) problem. This cuts 16 of 64
pending seven-package supports, leaving 48. No action, equation,
or particular physical wave is assumed. All ranks here use
characteristic zero or one-sided lower bounds on integer matrices.

## Statement

At doubled first height m=14 let the entire top be a G3 + b G4,
the transverse three- and four-forms. At 13 suppose the two
lowest spinor-form multiplicities u0,u1 sum to 2(a+b).
Then **b=0, a<=1**, and a=1 requires 1408 in the head.
Write S for the transverse spinor and Vh for its gamma-traceless
h-form (V0=S). The argument uses the actual 32-letter module,
not just a possible transverse character.

## Full rank on the two high species, not just on pure lines

Use the conventions of [TOP-FOUR](TOP-FOUR.md). The two low
slots are separately tight by the nonzero loops. The round trip of
[SEVEN-46](SEVEN-46.md) splits the kernels by species, with
equal kernels between the two low slots on each species. No
indexed dual G4 line misses both, by that same note. No indexed
dual G3 line misses V1: the partial trace of its projector is
128/84, strictly larger than five times 4/21, the maximal
[partial transpose eigenvalue](ten_hodge_exact.log) times the
number of holes at length 11. Use [SPIN-HOLES](SPIN-HOLES.md):
a last descendant after at most ten letters would have indexed
height at least four, above the head. Thus the forward first
map X vanishes on both low slots.

For a lowering label q differentiate the square on the free
quotient in the corresponding momentum direction, normalized
to get H(q)X(q)=|q|² on the top. The term in the other order
vanishes by height. Polarizing gives a return with symmetric
label part I. On a diagonal species the invariant return factors
through the Vh projectors for h>=2, with matrices on multiplicities.
Use the rephasing in SEVEN-46. For G3 the diagonal and distance-two
rows for h=2,3 are respectively (45,-7)/140 and (60,4)/105
(read down each column). Both distance-two entries are nonzero,
with numerator determinant 600. Thus the coefficient matrices
are (14/15)I and (49/40)I. For G4 the distance-two and distance-four
columns are (-2,9)/70, (-2,-16)/105, (1,2)/30. All pairs are
independent. The nonzero required diagonal forces a nonzero
scalar times I on each of the three high channels.

The cross maps must also be checked. A basis from G3 to G4 is
gamma wedge after each shared projector. Indeed gamma wedge is
ordinary up-incidence after rephasing, injective here. Reverse
maps are transposes. Clifford products on one and five axes are
symmetric, so test intersections of sizes three and one of the
input triple and output quadruple. Sum the projector column over
the triples of each quadruple. The two resulting columns are
(60,-12)/140 and (30,9)/105 with numerator determinant 900.
Thus the cross coefficients are zero in both directions.
[Exact rows](ten_levi_cross.rs), [output](ten_levi_cross.log).
Consequently the return after X is invertible channelwise on the
entire high input, so X is injective there even on mixtures.

## The off-Levi test

Use indexed duals with the top indexed positively, reversing the
height axis if needed. Pull them back by the word maps
Alt^k(32) tensor Y -> M on an equivariant lift of the head
Y=M/JM, J the charge ideal. Equivalently use the dual module
oriented with top +14 and apply the transposed word map with
charge duals identified using the invariant form. These pullbacks
are jointly injective since the head generates M by nilpotence.
There is no assumption of a grading of M itself.

Only +1 charge slots occur on the top pullback: the opposite
letter could be moved to act first on the top by anticommutation
at zero momentum, and kills it by height. Every off-Levi positive
root raises by two, so it kills all these slots. Hence it kills
the head coefficient separately. The common kernel in the head
is confined to height 3: otherwise a transverse highest vector in
that invariant kernel would be a full highest vector with wrong
first coordinate. The two possible head types 33111 and 33333
have height-three slices 3111 and 3333 respectively, once each,
by the highest-weight Levi rule. Thus only k=11 can read the top.

Take now the k=12 pullback at indexed height 13. This height
is also killed by the off-Levi raises since 15 is absent. The
part with one negative slot is prescribed: up to a uniform sign
it is the negative letter wedged with the k=11 top pullback,
by moving that letter first on the functional. The coefficient
tuples attained are exactly the image of the transpose of X.
By the preceding rank check this contains every high tuple
separately, with no low component. Two negative slots are
impossible. The all-positive part has head height 1.

Contract the top pullback with a head vector so that the result
f in Alt^11 S tensor Gj is a highest tensor of weight v=3111
or 3333. Equivalently take the coefficient of head weight -v.
Use the raising root (+2,+2,0,0,0). On the all-positive part
its letter action is zero, and its head action cannot contribute:
the required source transverse first coordinate is -5, whereas
both possible heads have absolute coordinate bound 3. Its sole
contribution is thus raising the negative slot by gamma_+, the
creation operator on bit zero, up to a nonzero common scalar.
For each exterior twelve-mask h the coefficient of

    (q,t) -> [gamma_+ q wedge f(t)]_h

as an element of S tensor Gj must lie in V0+V1: it annihilates
every high tuple. This is a necessary projection, not a claim
that the remaining off-Levi system is solvable. For 3333 one may
also use any of the other three axes with transverse entry 3.

## Two exact rank constructions

Use four exterior bits, creation, contraction and parity for
the gamma matrices. Null axes have pairing 1/2. The invariant
spin pairing matches complementary masks r and 15-r with sign
(-1)^popcount(r & 10), making each gamma self-adjoint. Thus
the dual letter for output r is gamma_+ applied to the signed
complement; insert with its exterior sign. Simple spin raises
are creator i times annihilator i+1 and last creator times
parity. Commuting with gamma gives the vector raises, including
the short step with coefficients 2 and -1. Impose all four
raises on f before the slot equations.

* [Three](ten_levi_head.rs) and [four](ten_levi_four.rs)
  introduce independent low-frame columns per mask: wedge one
  vector with two or three antisymmetrized dual gamma axes as
  in SEVEN-46. Full system ranks are [2155/2156](ten_levi_head.log)
  and [2975/2975](ten_levi_four.log).
* [Three](ten_levi_check.rs) and [four](ten_levi_four_check.rs)
  instead kill the low frame by a polynomial in LC, gamma
  contraction C followed by gamma wedge L. The Clifford relation
  gives [C,L]=9-2j on degree j, hence LC has eigenvalue
  (j-h)(10-j-h) on Vh. Use roots 21,12 or 24,15 respectively.
  The [ranks](ten_levi_check.log) and [control](ten_levi_four_check.log)
  give the same bounds with no auxiliary columns. In the three-form
  control the extra missing-V3 condition gains no modular rank;
  it is NOT a premise of the bound.

Over 65521 the two highest spaces before the slot equations
have nullities 7,5 in both tests. At axis zero the three-form
3111 has at most one survivor, and 3333 adds none. Four-form
ranks exhaust both blocks. Modular lower bounds suffice. The
top maps injectively into these spaces of intertwiners: on each
species the multiplicity vector determines an equivariant map
to the word space, determined in turn by those two highest
coefficients. A zero map would annihilate every word on the
head. This proves the statement, including the required 1408.

## Integer and trace checks

[Ledger](ten_levi_join.log), [checker](ten_levi_join.rs).
Three lists starting with 46 have top coefficients d,-d,d,a,b
as in SEVEN-46, with b=x46>0 and u0+u1=2(a+b) after d=0.
No u3 equality is required. This removes all three.

On the 20 marked lists starting 45,44 followed by 29 or 30,
without 27, the [direct column check](ten_levi_direct.rs)
uses the original rank rays. Top a=x45=x44, b=0. The low counts
are a plus and minus x29-x28-x30, so tightness forces
x29=x28+x30. This last equality is not imposed on the original
rays individually. A preliminary assertion doing so failed and
was discarded. The new bound sets a=1. For 14 lists every ray
has positive first entry; the coordinatewise maximum of the
ratios to that entry bounds the integer box. In [888 trials](ten_levi_direct.log)
twelve fail positivity of the character, the pair counts, or
the odd signed trace support. The remaining two get a separate
[even check](ten_levi_even.log): at the list ending 11 both
possible tuples have zero 66664 parent with nonzero scaled
trace -501930 or -1003860. This excludes a thirteenth.
The test uses [SPARSE-SUPPORT](SPARSE-SUPPORT.md): inverse
branch the signed trace divided by the shifted Pfaffian off the
zero last-coordinate slice. The reported index is the absent
parent, not a transverse Pfaffian eigenvalue.

[Independent enumeration](ten_levi_lattice.rs) intersects the
projected rank cone with the multiplicity caps, then checks
the odd trace; the ledger additionally checks the even bank.
The [integer log](ten_levi_lattice.log) includes conditional
pair and trace filters. Seven of these twenty supports remain.
In particular the list ending 20,9 still allows (1,1,1,2,1,1,1)
under these tests. No wave or existence inference.

[Gauge diagnostic](ten_levi_gauge.log) is separate. At one
eleven-mask the direct and lifted terms cancel, rather than
obstructing the residual line. It is not a full gauge check and
no rank or exclusion above uses it.
