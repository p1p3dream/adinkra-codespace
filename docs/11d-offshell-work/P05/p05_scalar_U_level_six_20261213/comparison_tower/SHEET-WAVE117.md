# The wave survives in the quotient, not in either geometric intersection

This resolves the wave-incidence alternative in [SHEETS117](SHEETS117.md)
and [FOLLOWUP117](FOLLOWUP117.md), without identifying the reflection
halves with the geometric sheets. For [STRICT-DECISION](STRICT-DECISION.md),
outcome irreducible holds only for the saturated criterion over rational T, and the same note shows the selected module cannot be ordinary supergravity through zero while every ordinary-vertex model is saturated-reducible.

## A. Contract and result

Pull back the actual matched lattices along u²=p². On the nonzero
branch write M_i,S_i for the intersections with geometric summand i,
i=1,2, **not** the images of Laurent projectors. Then:

* Each D:M_i -> S_i is a unit on the normal trait. Neither field
  inclusion contains a nonzero ordinary wave after reduction.
* Their common half-dimensional field image at the branch maps
  isomorphically onto the common equation image.
* Dividing the full pair by **either one** of these integral subpairs
  gives an arrow with all 256 wave directions. It has 36,699,904
  unit factors and 256 factors of order **two** in u, not simple
  factors in u. Its generic field has one absolutely simple joint
  constituent. There is no regular joint splitting of this quotient
  sequence across the branch.

These are properties after ramified base change. They do not produce
a half-rank deletion over rational T. They do not replace the ordinary
first normal in the original unramified parameter by a first normal
in u. The latter vanishes.

## B. From an existing odd panel to the missing even line

Work in the [corrected compact frame](../../p05_117_transverse_restriction_20261212/regular/ambient/README.md),
after removing the active matrix algebra and setting t²=δ, with
δ=-p²/4. Thus t and u differ by a constant after a phase extension.
Use X=128 for the even creator-mask chirality, Y=44+84 for the odd.
In the reference frame the two reflection multiplicities each
restrict to 128+432. Let v be the odd raw-count invariant in X times
the negative reflection multiplicity. Its least count is 5 and its
equation primitive has the nonzero ordinary read. Write w for a
nonzero invariant in X times the positive reflection multiplicity.
This line is unique by Schur. Its counts are even. It suffices to
prove that w has *some* component at count at most two.

Use the [archived source and signs](../../p05_117_transverse_restriction_20261212/regular/ward_spinor/README.md).
For A=X or Y the same evaluation is available:

    V9 tensor Hom(X,A) -> A tensor M_plus,
    e_a tensor E_yx    |-> E_yx J_a v.

Here J_a is the mixed infinitesimal operator on the multiplicity
after the full charge implementer is subtracted. It exchanges
reflection signs and commutes with the charge factor. The map
intertwines Spin(9): v is fixed, J transforms as the vector and
the matrix units transform by conjugation. In the source the paired
axes a=1..8 are the sum/difference axes in source.rs, not the
orthogonal ones. The common factor two of the native rows is harmless.

Let Z be a compact invariant in the A=X source. Postcompose every
matrix unit by the **same radical charge q(0)** on its output.
Evaluation of q(0) Z is q(0) applied to the evaluation of Z.
This follows by associativity, not by differentiating the
multiplicity action. The spectator twist is the same as in the
original 65 columns; the active-right masks used below have even
parity. The raw charge changes physical count by exactly +1 or -1
in each term: it changes a single exterior bit and does not change
lambda degree. Thus a nonzero count-one read of q(0) Z proves
simultaneously that Z evaluates to a nonzero multiple of w and
that the least occupied count h of w is 0 or 2. No statement
about vanishing of unsampled coefficients is needed.

### An integer certificate in the archived 65 columns

Let B be the following linear combination of the 65 integer sources
in their serialized zero-based order (build(true), weight 1111):

    -36 8 -10 0 -18 0 -20 8 -8 20 0 -8 -8 20 0 0
    -12 0 -8 4 0 0 4 36 0 -16 -4 4 -12 0 0 0
    12 -12 -12 -16 -4 4 0 0 0 -4 -4 -4 12 0 0 0
    -9 6 -3 0 -4 2 0 -18 0 -8 4 -2 -3 -5 -4 -2 0

In the source rotation convention, let R_ij act on the vector plus
the commutator on the matrix, scaled by eight. Define

    B' = R_80 R_60 R_40 R_20 B
    Z  = (q(15) B + q(0) B'/4096)/2.

All divisions in this reconstruction are exact. The [reverse
reader](sheet117_even.rs) checks all 36 R_ij Z = 0 with integer
accumulation and verifies q(0) Z = B literally. The root matrices
are the small signed oscillator lifts: for an entry the absolute
sum before reduction is at most 4 axis pairs times 16 terms times
4, below half of 65521. Thus centered lifting of the primitive
entries is unambiguous; the 65 source tensors themselves are the
actual small integer tensors used in making the row file. Their
modular independence is not required. Z has 2048 entries, maximum
absolute value 128. B has 1024 entries. Replacing q(0) by q(15)
fails the identity (opposite weight). The [forward search](sheet117_even0.rs)
obtains half these coefficients modulo 65521. The integer certificate
makes its pivot choices and any modular lift of its nullspace
unnecessary for the inference.

## C. Executed checks

No new physical evaluation. Used the original [65-column rows](../../p05_117_transverse_restriction_20261212/regular/ward_spinor/rows.log)
(SHA-256 d27c9d87f1a8dab27df987c2d5cba6985bb2ecac0af3f15a5faabeb1a17a7750).
Both local manifests matched, 35 direct entries. Number only lines
beginning with "row ", starting at zero. The exact signed dot
products on the stored representatives and their reductions are:

| row | (lambda degree, right, exterior mask) | sum | mod 65521 |
|---:|---|---:|---:|
| 17 | (0,252,65533) | -5030584 | 14533 |
| 35 | (0,250,65531) | -3356104 | 50988 |
| 54 | (0,249,65527) | -2921156 | 27289 |
| 69 | (0,246,65527) | -6495942 | 56158 |

All have count 0+16-15=1. These are four functionals on **one**
tensor. One suffices since the upstream normalization is integral
at the prime. This uses the saved full rows, not an inference
from the rank-38 minor. The earlier transpose audit covered only
its own minor; the present readers independently check the source
combination, not every native coefficient of the archive.

[Exact output](sheet117_even.log) and [search output](sheet117_even0.log).
Replay from this directory:

```sh
set -eo pipefail
out=$(mktemp -d)
for stem in sheet117_even0 sheet117_even; do
  rustc --edition=2021 -Awarnings -O -C overflow-checks=on "$stem.rs" -o "$out/$stem"
  "$out/$stem" | diff -u "$stem.log" -
done
```

## D. Integral consequence

As in SHEETS117 the compact sheet lines are v ± w up to normalization.
T_t rescales count j by t^j. For the saturated equation lattice the
pole allowance is min(5,h). For its field image it is min(3,h):
on the odd line the primitive maps to a generator of the full
length-two cokernel, whereas on the even line the comparison is a
unit. The two raw parities prevent cancellation. Since h<=2 these
allowances coincide. The restricted cokernel embeds into the full
one by intersection, and after active removal the latter is a
length-two trivial compact module. Exact compact invariants detect
any nonzero submodule. Thus the restricted cokernel is zero.
This deduction does not need to decide 0 versus 2.

By torsion-free quotients the intersections are subbundles on the
punctured branch. Deck exchange identifies their reductions. The
snake lemma applied to either subpair gives an isomorphism on the
full and quotient cokernels and, after specialization, on their
wave kernels. The order-two factors follow from δ being a unit
times u², and 36,700,160 - 256 = 36,699,904. The calculation on
the split pinned trait transports throughout the nonzero null
orbit by covariance and descends for the asserted rank and unit
properties. At the vertex no such fibrewise injection is assumed.
