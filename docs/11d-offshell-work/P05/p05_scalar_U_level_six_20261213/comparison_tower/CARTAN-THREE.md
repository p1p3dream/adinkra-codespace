# Three Cartan rows and a monotone exclusion

Work in [ORDER2](ORDER2.md), with its characteristic-zero comparison
and homogeneous free-image assumptions. Use J for the 302016 row,
C for 4224 at 1:8, R for 137280 and G for the full Cartan differential.
These letters name operators; C here is not the image module.
All three factor through G. R has a second presentation but the
quintic identity in [CARTAN-COORDINATES](CARTAN-COORDINATES.md)
identifies the kernels.

**Any two of J,C,R detect G. Any list containing R fails the
free-image test, even with additional rows.** The latter statement
does not assert that R alone detects G. In conjunction with
[GD-HOOK](GD-HOOK.md), every list containing two of these three
rows is excluded as well, including the pure C endpoint left out
of GD-FLIP. These statements concern strict local free discarded
images of the specified ordinary parent only.

## Kernel tests at generic momentum

Use the non-null parity momentum and the point signs, order of
creators, five lowest quartic vectors and cyclic presentation in
[CARTAN36960](CARTAN36960.md). Test w in im G on one Clifford simple.
In the plus pencil x = e_0 + z e_16 use v_h for the value on the
h-th coefficient of x^4 in monomial-dual convention. Strings and
the Cartan cycle are necessary for the full calculation. For J
one can instead impose the [one-flip equations](PENCIL.md) on
the previously certified 29 possible highest types (both signs
retained). With this pencil sign the constraints are

    c(0)v_h = c(16)v_h = 0,
    c(2^j)v_h + c(2^j + 16)v_(h-1) = 0, 0 <= j < 4,

including both endpoints. This sign change is just v_h multiplied
by (-1)^h relative to PENCIL. The logged J nullity before the
additional tests matches every saved multiplicity.

For C use row4224_0 + 8 row4224_1, converting the five indices
to signed spinor points. For R use the actual lowest tensor of
weight -(5,5,3,3,3) in spinor times the Cartan quartic dual.
[Seed constructor](j137_seed.rs): start with the fourth power
of the empty mask and raise its four slots via the adjacent and
short simple roots. Match a distinguished spinor so that the bit
counts on all five slots are (0,0,1,1,1). Solve all five simple
lowerings on these tensors. The [nonzero integer result](j137_points.tsv)
annihilates under every lowering, sufficient by multiplicity one.
The B5 descent is in point coordinates, so no second sign conversion.

For each lowest tensor take its B5 raising words through zero
crossings for C and one for R (crossing between positions four
and five). Retain probes independent modulo D5 positive raises.
Only necessity is used. Quartic values are computed by D5 word
expansion against the five values, lifting and substituting every
retained row over the integers. The four C probes and eight R probes
are on the same vector when tested jointly. Use the entire modular
nullspace at each restriction, never assume modular zeros lift.

| Necessary inputs | Signed types | Variables | Multiplicity before extra rows | Remaining upper bound |
|---|---:|---:|---:|---:|
| J then C | 29 | 1693 | 36 | 0 |
| J then R | 29 | 1693 | 36 | 0 |
| cycle then C,R | 382 | 31699 | 2002 | 0 |

The cycle calculation also restricts each row separately. In the
logs the three final columns on each caps line are C, R, joint.
The summed **multiplicity caps** are 154, 2, 0. In particular
on im G the kernel of R can only contain the D5 weights

    X+ = (6,6,6,6,6),   X- = (6,6,6,6,-6),

at most once each per simple. No lower rank is inferred from
this upper bound. The two polarizations use opposite creator
parities and root and pivot choices, at 2147483647 and 1000000007.
They share the pencil and elimination method. Receipts:
[J,C](jc_cartan.log), [other](jc_alt.log);
[J,R](j137_cartan.log), [other](j137_alt.log);
[C,R](c137_cartan.log), [other](c137_alt.log).
Full column rank modulo a prime suffices in characteristic zero.
Equality of generic kernels gives equality over the germ since
the targets are torsion-free.

## Why additional rows cannot save R

Let K be the joint kernel on N for any list containing R. Under
freeness the restriction of its origin character to D5 is

    generic(K intersect ker G) + generic(G(K)) + Res(55 + 32 + 1)

by [PLANE36960](PLANE36960.md). The first term has doubled
first-four weight sum at most 32: the ker G [multiplicity
character](g_char.txt) has maximum 20, and the opposite Clifford
factor F contributes 12. Equivalently use (1408 - 55) F + 2
before restoring F. The Tor correction is also below 36.
Since the maps are strict the middle term is F times a subset
of X+, X-. This is a generic-fibre assertion, not a Clifford
splitting at zero.

At first-four sum 24 the top of X+ or X- is an SL4 singlet
with fifth coordinate +6 or -6: all first four entries agree,
and no simple lowering outside the first three preserves the
sum. For F, realize the exterior algebra on the even masks.
At sum 12 include the five letters with more than two of the
first four bits occupied, exclude those with fewer, and choose
an arbitrary subset of the six two-bit letters. Their fifth
coordinates are all -1, the mandatory letters sum to +3 there.
The optional space is exterior square of the four. Its exterior
algebra has SL4 invariants only in degrees zero and six: it is
the vector of Spin(6), with no proper intermediate invariant
alternating form. Thus the only top singlets of F have last
coordinate +3 and -3. [Audit](c137_audit.log) also checks this
by the 24-term alternant. These Levi highest vectors are D5
highest since the remaining positive simple steps increase the sum.

Consequently a surviving X+ forces (9,9,9,9,9) but neither sign
can supply (9,9,9,9,7). This contradicts interlacing: each B5
type supplying the former has shape (a,9,9,9,9) and supplies
the latter. The same comparison with negative last entries
rules out X- even without assuming sign symmetry.
[Full character product](c137_extreme.log) gives the same gap.

Thus if the image were free, G(K) would be generically zero.
It is torsion-free, so K lies in ker G already. Adding the
274560 detector leaves the kernel and hence the abstract image
unchanged. [G-LOW](G-LOW.md), [SCALAR-BRIDGE](SCALAR-BRIDGE.md)
and [GD-HOOK](GD-HOOK.md) exclude every such list. The proof
does not use monotonicity of nonfreeness under adding rows.

Build readers with Rust 2021, optimization and overflow checks.
The seed reader writes the point table to stdout. Logs match
source basenames. Verify the receipt manifest without replay.
No physical states, kinetic tests or strict closure claims follow.
