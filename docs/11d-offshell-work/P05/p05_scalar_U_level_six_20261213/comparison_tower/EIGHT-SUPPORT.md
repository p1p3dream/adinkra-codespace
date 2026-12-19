# A strict free deletion requires at least eight massive packages

Use the [free-deletion assumptions](FREE-DELETION.md) at the momentum
origin, in characteristic zero. For an even Spin(11)-covariant
surjection N -> C before equations, commuting strictly with all 32
charges and with nonzero C free over the
local momentum ring or its completion, the generic massive Clifford
multiplicity space must involve **at least eight distinct Spin(10)
packages**. Count last-sign partners together, not copies. This
strengthens [seven](SEVEN-SUPPORT.md), independently of the
[1121 multiplicity floor](FREE-1121.md). C is the part to discard.
No grading, bound on differential order, kinetic form, or wave
condition on C is needed. This is not an existence result for eight.

## Exhaustion and notation

[First screen](SEVEN-LONG.md), [last screen](SEVEN-DISTANCE.md).
The [ID checker](ten_terminal_ids.rs) checks uniqueness and nesting
from all 13,932 post-rank supports, including the 3,155 strictly
priced removals at the 6,620 stage. [Counts](ten_terminal_ids.log)
end at the three supports below. It also checks the top layers on
all their saved cone rays. The rank of a candidate map is not the
criterion. The proof uses necessary properties of an actual quotient
on each full positive support. The old all-pairs job is not an input.

Write W0 for the highest layer of M=C/mC, at doubled first height m,
Wj for height m-j. X lowers and Y raises. Transverse Spin(9) types:
S=16, Z=128, Gj is a j-form and Hj the traceless (j,1)-column hook.
Vi is a gamma-traceless i-form spinor, V0=S and V1=Z.
All weights below are doubled. Follow [SEVEN-LEVI](SEVEN-LEVI.md)
and [SEVEN-HEADLINES](SEVEN-HEADLINES.md). For each first channel,
K is the forward kernel on input multiplicities, U=Ann K is the
transpose image, and D is the kernel of the indexed dual action.
The F slot equations hold on U, and the occupied-letter equations
hold on D. Both take place in the SAME head reading. Pullback is
injective: a functional vanishing on all head words vanishes on M.
For W0 only length k=m-3 with head 3111 or 3333 contributes.
No splitting by word length is being assumed.

## Seven transverse derivatives, only first jets

Use the differentiated brackets in [SEVEN-CAR](SEVEN-CAR.md).
Correction to its height sentence: the transverse first derivative
D_i of Q=X(q) **lowers** by one, while Y raises by one. This follows
since the transverse parameter has height zero. On Q-homology both
operators are well defined, with

    {Y(b),D_i} = c_i(b) I,     c_i(b) = const B(b,gamma_i q).

Indeed the extra term is a Q-anticommutator and the other brackets
with Q vanish. For Q alpha=0 on the top, commute Y letters through
an ordered D product, one at a time. Y kills the top. Laplace
expansion gives

    Y(b_r)...Y(b_1) D_i1 ... D_ir alpha = det[c_ij(b_l)] alpha.

First this holds in homology, then literally since there are no
Q-boundaries on W0. No two D's are exchanged. These are compositions
of first derivatives on the same fibre, not terms of a seventh jet.
In particular this does not use exactness at an isotropic charge.

The equivariant joint Y^r map into exterior r-label duals times W0
therefore contains the prescribed wedge times alpha. On the other
hand it factors through words of length k-r on head height 3: apply
it to a generating head word and use anticommutation to read a top
word. Every other length or head height gives zero by SEVEN-LEVI.
All r added labels have height +1, and so do the remaining k-r.
Thus the absolute first transverse coordinate in the image is
bounded by k-r+3, even when M has no word grading.

Take q=mask 0 + mask 14, all with bit zero clear. For r=7 use
axes 1,2,3,5,6,7,8 (creation, annihilation, parity conventions of
SEVEN-CAR). Their gamma images have first coordinate -1 each;
pairing against complements of masks 2,4,8,12,10,6,0 gives a
diagonal minor -1. Substituting axis 4 kills it.
[Integer controls](ten_sevenfold.rs), [output](ten_sevenfold.log).
In particular a pure-weight top vector of coordinate w with
|w-7| > k-7+3 cannot be killed by X(q).

## 44,43,30,29,28,27,20

Pure G2 at m=14. Use every pair of eleven-mask and two-form of
weight 3111 or 3333 (725 and 76 columns), all four simple raises,
and the axis-zero F reader. On S times G2 let P=LC be gamma
contraction then gamma wedge. Its eigenvalues on V0,V1,V2 are
16,7,0. The V1 test uses P(P-16); rank 801 excludes any forward
V1. [Single tests](ten_44_slot.log) at 65521 leave nullities
3 and 1 for V0 and V2 alone. Now both are mandatory on every
forward top line. Indeed if only one were present, its Johnson
row would have to produce the identity symmetric part; the
distance-two entries 1/36 and 1/28 in [SEVEN-MARKED](SEVEN-MARKED.md)
are nonzero. Hence both transpose images are the whole dual
multiplicity space. Joint vanishing means applying P-7.
[Joint reader](ten_44_joint.rs) at 1009 gives [801/801](ten_44_joint.log)
for this too (first line labelled F2 total uses the numeric tag 02).
Entries are integral, with no projector denominators. As positive
controls, P-7 kills 480 nonzero P(P-16) basis images over the
integers, each broken by five wrong shifts. This excludes the
forward requirement, not a separate dual-only test.

## 45,44,30,29,28,27,20

Pure G3 at m=14. Each of F2 and F3 leaves at most the same single
3111 tensor and no 3333 tensor: [individual bounds](ten_77_high.log)
before the optional occupied V0 rows, using 1552 and 220 columns.
[Exact tensor](ten_r03_exact.rs) in the identical exterior order,
complement pairing and LC convention satisfies both tests and
misses occupied V0, as in [SEVEN-TWO-PRICES](SEVEN-TWO-PRICES.md).
Thus U2+U3 lies in D0. By the nonzero V0,V1 edge of
[ADJACENT-BLOCKS](ADJACENT-BLOCKS.md), D0 lies in U1. But
[F1](ten_45_low.log) leaves no 3111, so U2=U3=0. This uses
injectivity on multiplicity functionals, not a count of images
without their kernels.

Only V0,V1 remain. On each line alpha=e4 wedge e1 wedge e6
is killed by X(q) by [the contracted blades](ten_car107.rs):
gamma4 kills q, and gamma1 gamma6 kills q by duplication or
vacuum. Its coordinate is -2. The sevenfold requirement is
|-2-7|=9 > 7. Impossible.

## 28,27,18,17,15,14,13

W0 at m=13 is s S + z Z, with z=x28 positive, s=x27-z
possibly zero. H3 and H4 have capacity z each and G4 has s+z.
By the tight-edge and loop argument in [SEVEN-SHORT](SEVEN-SHORT.md)
D=U at H3 and H4 with identical Z subspaces, and the G4 kernels
split by species with the same Z parts. At H3 the simultaneous
F and occupied-slot requirements have zero kernel. Therefore
there is no forward H3,H4 or pure Z contribution to G4.

On any Z line the weight -3 space is e4 times the eight spinors
with bit zero clear (already gamma-traceless). X(q) is injective
there by the sevenfold inequality: |-3-7|=10 > 6. Its target at
weight -4 can only be H1 and H2. The slices have dimensions 1
and 7, respectively: the doubled null axis twice, or that axis
times its wedge with one of seven transverse vectors. These are
already trace-free with zero exterior projection. Each type occurs
once in S times Z. A single line can therefore use at most one
copy of each, so it needs both. This proves full forward ranks
on the Z multiplicities in H1,H2.

Consequently every Z functional satisfies both F hook tests.
Impose these on the Z part of any G3 transpose image, with its
S part unrestricted. The joint F system including G3 has zero
kernel. Thus X has no G3 either. Every Z line now uses only
G1,G2,H1,H2, impossible by the short-Z two-letter argument
in SEVEN-SHORT.

### Complete mixed columns and signs

Use all weight columns of exterior 10 of S times (S + vector
times S) at 3111 and 3333, with gamma trace zero on the latter.
The separate S copy has sentinel index 9. There are 5326 and 724
columns; impose the simple raises on all factors. Read the F slot
by wedging gamma_+ on the test spinor, the occupied slot by signed
removal of its metric dual. For a hook use a null axis times a
blade containing that axis but not its mate. These probes have zero
trace and zero exterior projection, so need not span the hook.
For G3, a test triple T reads gamma(T) on S, and gamma(i_v T)
on v times spinor. These are nonzero intertwiners (use three
creation axes and a mate-axis vector with spin vacuum on Z).
The relative nonzero scales can be absorbed into the two independent
multiplicity functionals. Contraction uses twice the metric (1 for
a null mate, 2 for parity). Only triples without paired axes are
needed, so no relative paired-blade normalization enters.

[H3](ten_28_both.log) at 65521 leaves 1,0 before the occupied
rows and 0,0 afterwards. [Mixed test](ten_28_null.log) leaves
5,3 after H2,H1, then 0,0 with G3. [Metric control](ten_28_metric.rs)
changes prime to 1009, column order, row order and hook order,
uses only unpaired blades throughout and applies each transposed
blade on the first spinor using the complement metric. It agrees
on both [zero kernels](ten_28_metric.log). Modular full column
ranks are lower bounds over characteristic zero on the entire
systems, including the highest and gamma-trace equations. No
deficiency is inferred from one modular rank. Exploratory mixed
blade tables allowing paired axes are not used for G3.

This leaves zero unresolved seven-package supports. Larger supports
and more general gauge reductions remain open. Neither the 256
nonzero-null wave, the 583 ordinary origin cohomology nor the
329273 matched-image defect counts discarded fields. Ordinary +2
and raw -4 are unchanged. No action or general irreducibility
claim follows.

