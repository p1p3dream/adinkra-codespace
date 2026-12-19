# The vector-spinor two-letter test and spare first images

Continue [the 138 supports](SEVEN-HEIGHTS.md) in the characteristic-zero
[strict free deletion test](FREE-DELETION.md). Only the discarded
free quotient is tested. All uses of the opposite side mean indexed
transpose, not a chosen metric. Write S=16, V=9, Z=3111 (dimension
128), G_j the blades and H_j the 4,2,...,2,0,... hooks with j
nonzero coordinates, in doubled Spin(9) notation.

## Scalar tops: 14 + 4

Use [the ledger](ten_scalar_spares.log) and its [separate column
audit](ten_spare_face_audit.log). At first height m=14 or 16
write W0=d scalars. The 14 lists with 42,28,27 or 104,78,77 have
W1=(d+c)S+zZ, z>0, and W2 contains c+z G4 and z of each H_j.
Only V is added two steps down by a scalar top, affecting none of
these counts. Thus [FORM-TOPS](FORM-TOPS.md) applies verbatim:
after the mixed swap the four hooks and G4 are tight. A common
missing hook line misses G4 too, contradicting the fixed-label
weight 12 test, even when G1,G2,G3 have more copies.

For the other four, W1=(2d+s)S and d<16 by the incoming cap.
Let L,R be the forward and indexed dual first images. On
Ann(R)/L and Ann(L)/R use [DESCENT](../compensator/DESCENT.md).
These paired spaces have s spinors each. The reduced capacities
u_j are after the swap (d of every grade) and two-letter images
(d apiece both ways in G2 and G3). See also [FREE-1121](FREE-1121.md).
The vector descendant of W0 exactly cancels the G1 swap in the
highest-weight row count. The columns give u0=u2, u1+u2=2s, u4=s.

Write a_j,b_j for the two reduced kernel dimensions. A dual spare
line missing G2 can be changed by a section of R to kill G2
literally: the map onto its two-letter G2 is an isomorphism on
multiplicities. All opposite letters kill this representative
since it is in Ann(L). Thus [SPIN-SWAP](SPIN-SWAP.md) at m-1>=13
gives b2=0 by the dual head bound. The reduced forward G1 and G2
kernels are disjoint by DESCENT (no G2 implies no G0, and G3,G4
alone fail the profile). Hence a1+a2<=s. Also a2>=2s-u2 and
b1<=s-a2 by transfer, so a1>=s-u1+a2. This gives u1+2u2>=4s,
hence u1=0. For the four lists beginning 104,77,45,44 with
tails 9,8,0 or 14,9,8 or 9,8,1 or 18,14,9, the independent
audit checks u1>=d>0 on the rank cone. No other price is needed.

For future use u3>=2s under the same scalar hypotheses. Indeed G1
absent forces full G0 and G2 both ways by consecutive transfers.
A dual G4 miss is literal since neither G1 nor G4 occurs in the
two-letter images. At equal spin labels v the action is (v,v)c
with c nonzero in G0. The square kills c on the lowering side;
Ann(L) and anticommutation kill it on the other. This violates
the head ceiling at m-2. So G4 is full on the dual and empty
forward. G0 requires G3 forward, and the G4 transfer requires
G3 on the dual. This extra inequality is not used for the count.

## Shared setting for 11 further supports

The top is S^s + Z^z with z>0; p=s+z. Write A_j,D_j for the
two hook kernels. H3,H4 have capacities z and G4 has p.
Use [the first-jet inequalities](TOP-FOUR.md), [adjacent
transfers](ADJACENT-BLOCKS.md) and [loops](PF-LOOP.md).
All needed edges are also in the explicit blade and hook tables.
At H4 the loop gives complementary annihilators. The tight edge
gives A3=A4=A and D3=D4=D=Ann A. At G4 the loop transfer is
diagonal with a nonzero scalar on each species. The H4 cross
term puts the Z projection of the forward G4 kernel inside A,
and the opposite projection inside D. Conversely pure insertion
of A annihilates the opposite kernel under the loop, so belongs
to the forward G4 kernel by tightness; similarly for D. Thus the
G4 kernels split by species. These arguments allow arbitrary mixing
before imposing the equations.

### The seven with 78,77,48

Here H1+H2 capacity is 2z; G1+G2 capacity is 2p. Equality on each
edge makes opposite kernels exact annihilators under that edge.
In particular A2 is inside A inside A1 by H2-H3 orthogonality and
A1=Ann D2. Likewise D2 lies in D inside D1. A nonzero A2 or D2
line misses all hooks and G4. This fails [the unit-label torus
test](FIVE-MIXED.md): the fixed torus reads 12 on Z, at most 10
on G1,G2,G3. Thus A2=D2=0 and A1,D1 are full. G1 kernels are pure
S by the H1 cross term. Hence every pure Z insertion belongs
to both G2 kernels by G1-G2 equality.

Take a nonzero line in A or D. It now uses at most G1,G3,H2.
Apply [SIX-GRID](SIX-GRID.md) on this line, projecting the
whole-top return to it. The invariant must have identity symmetric
part, but the three columns of (B-9)(B-5)(B+3) are independent.
[Exact elimination](ten_z_profile.log) uses the Casimir ladder,
pivots 0,1,2. [Independent minor](ten_z_minor.log) from blade
and hook norms expands the polynomial and reads 25219 modulo
65521 on the first three rows. The first development reader
misindexed the hook column and failed the row sum; the signed
rung equality and all row sums are asserted by the corrected
reader. No other column independence is assumed.

### Four with 28,27,18,17,14

G3 has capacity p. On the G3-G4 edge the exact annihilator
therefore agrees with that on the G4 loop: the opposite G4
kernel splits by species so the different nonzero scalars do
not matter. A nonzero A or D line thus misses G3,G4,H3,H4.
Only G1,G2,H1,H2 remain. The following new test forbids this.

## A short Z line cannot support even two letters

Use symmetric compact gamma matrices. Write a vector-spinor as
z_i=gamma_i t_i with sum t_i=0. Lift first-image functionals to
nine matrices in blades of degrees 0,1,2. This gives
9(1+9+36)=414 dimensions. Restricting to Z removes the common
gamma trace: matrices C gamma_i, with C of grade zero or one.
Indeed those are precisely the masks low after multiplication
by every gamma_i. Remove also the totally alternating three-form
in V tensor exterior-square V. This leaves 414-10-84=320
dimensions. The V tensor blade decomposition leaves exactly
G1,G2,H1,H2 once each (9+36+44+231); the last removal is an
orthogonal choice before restriction, not a claim that restriction
preserves blade grades.

On this lift every second functional at equal label q is a sum of

    (q^t gamma_M gamma_i t_i) (q^t gamma_M gamma_i u_(i,R)),
    |M|<=2, R=M xor {i}.

The second factor is arbitrary linear in q since the blades are
invertible. For masks R of size zero or one set sum_i u_(i,R)=0
by removing the common term, invisible because sum t_i=0.
For a triple R impose the sum over its three axes equal to zero:
these are the exterior-removal equations, not extra gauge freedom.
The contraction sign putting i into the triple agrees with the
reordering sign of gamma_M gamma_i, so their product is positive.

Polarize the square-zero identity on all 136 symmetric blades B
(grades 0,1,4). Conjugation by gamma_M gamma_i acts by the sign
(-1)^(|B||R|-|B intersect R|) on B. Cancel B. The signed sums of
the u_(i,R) must be independent of i by the single relation on
the t_i. This is the same 414-variable system on each of sixteen
spin coordinates. The 94 normalizations leave exactly 16*320
coefficients before polarization. [Character signs](ten_z_alternate.rs)
give 1088+94 rows, [rank 414](ten_z_alternate.log) modulo 65521.
[Direct Clifford products](ten_z_direct.rs) instead compare adjacent
axes, reverse pivots and pin one common coordinate rather than
averaging. The [control](ten_z_direct.log) reads ranks 395,405,414
modulo 1009 before pinning, after pinning and after removing triples.
Full column rank proves vanishing in characteristic zero.

The first image of the marked line consequently consists of cycles
for a fixed unit charge q. Its H2 projection must be present, since
G1+G2+H1 has dimension 89<128 and the charge injects on the line.
Hence the image contains a whole H2 copy of dimension 231. Every
cycle at this height must come from the top under q by the
differentiated square. Project onto this copy alone. S times S
contains no H2, and all Z copies contribute the same fixed-label
map up to scalar by multiplicity one. Its image has dimension at
most 128, a contradiction. This projection deliberately omits G2,
which could receive additional contributions from the top spinors.

## Reconciliation

[Column test](ten_pair_sets.log) and [independent ray audit](ten_z_sets_check.log)
give seven and four disjoint cases. After 138-18-7-4 there are
**109 undecided supports**. Use the pending rows in the latter log.
The box pilot, the two special prices in ten_pair_gate and the older
all-pairs job supply no exclusions here. No claim of a constructed
module, full off-shell irreducibility or global action follows.
