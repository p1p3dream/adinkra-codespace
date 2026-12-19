# G plus D passes the nonzero-null wave test

**Result.** Under the ordinary comparison and the exact generic kernel
calculation [GD-EXACT](GD-EXACT.md), the quotient onto the actual
image C of (G,D) annihilates the ordinary wave at the generic null
prime. Equivalently the **retained** kernel contains lifts of the
whole wave. This resolves one of the two gates in [MIXED](MIXED.md).
It does not settle freeness at the origin. No inversion of a vanishing
momentum coordinate in a field redefinition is being proposed.

## 1. Why a compact rank comparison suffices

Take the normal trait p=k+t l with k,l complementary nonzero null
vectors. Choose k as the active half, so the 16 active Clifford
generators have a constant nondegenerate form and the other block
is proportional to t. Work in characteristic zero. Take multiplicity
for the active simple and then Spin(9) invariants. Call this exact
operation P. In coordinates the active theta algebra leaves the
right spin factor S=44+84+128, not 256 trivial copies. Both the
matrix-unit projection and taking invariants act on constant finite
coefficient representations here, hence commute with specialization.
The one ordinary wave simple has a compact trivial multiplicity.

Let A, B, I denote the gravitational coefficients, their Cartan
quotient and the kernel. The only map needed on the input side is

    T(t) : P(I_3 tensor exterior theta) -> P(B_3 tensor exterior theta),
           x |-> D(p)x .

D is the second 4224 anchor via 17160, not the ordinary differential.
It kills incoming gauge, and G vanishes on this whole source for
every t. Over the fraction field T factors through ker G on N. This
gives an **upper** bound without assuming I exhausts that kernel.
The D5 characters on the parity ray restrict to this same Spin(9)
by rotation and scaling after field extension. The non-null 65536
simple factors under the two Clifford halves as 256 times 256.
Consequently count 44,84,128 in the Spin(9) restriction of each
multiplicity character, with both last signs, precisely once.

| spectator partner | ambient B3 | ker G on N | joint kernel X |
|---|---:|---:|---:|
| 44 | 56 | 145 | 89 |
| 84 | 168 | 256 | 91 |
| 128 | 224 | 394 | 170 |
| total | 448 | 795 | 350 |

See [D5 folding](gd_defect.rs) and [direct shifted alternants](gd_verify_compact.rs)
with [check](gd_verify_compact.log). Thus rank T(t) is at most
795 - 350 = **445**, not 448. This bound uses both the kernel
character and the actual inclusion X in ker G.

The null computation below gives a 445-minor which is a unit on
the trait. Split it off. The Schur complement vanishes over the
fraction field, hence over the DVR. Every null vector in ker T(0)
therefore lifts integrally to ker T(t).

By the [Cartan boundary](../../p05_full32_cartan_boundary_minor-20261203.md)
and [ideal comparison](../../p05_full32_cartan_ideal_first_normal-20261203.md),
a generator of the physical multiplicity can be represented by a
closed x in P(I_3 tensor exterior theta) at k. Explicitly subtract
an incoming lift of the Cartan primitive. Ordinary closure implies
D(k)x=0 because D factors through the ordinary outgoing differential.
Lift x as above. Its image in N lies in the joint kernel over the
trait and specializes to the nonzero wave. Restore the active
matrix units to obtain all 256 directions. Neither uniqueness of the
representative nor exactness of any other compact sector is needed.

This is stronger than saying the two ambient symbols vanish on a wave.
For the generic null point, extend residue fields to choose the null
frame, or use the smooth family of translates of k+t l: orbit
tangents span the tangent hyperplane and the normal has nonzero
quadric derivative. At the generic point over the divisor this
induces a flat local extension of DVRs (the uniformizer goes to a
unit times t). Kernels and actual images commute with this flat
extension; the vanishing descends by faithful flatness. In the
completed germ one may equivalently localize the homogeneous
polynomial module first and use flat completion. No assumption about
arbitrary nonflat base change of an image at zero is made.

## 2. Certificate of the lower bound

Work modulo 2147483647 to prove a lower bound only. Use doubled
four-coordinate compact weights. At null let j count radical
lambda plus radical theta letters. The two contractions in D
use one distinguished letter and one polynomial insertion. In a
dual row of output radical degree r, the two indices plus the
input cubic have r+1 radical letters in total (five indices of
total last weight 3-2r). A radical operator contracts; an active
operator preserves radical count. Thus T(0) sends count j to j-1.
There are no cross-count cancellations. For j=3 through 18 the
witness ranks in order are

    2  6  12  22  32  42  52  56  56  51  41  31  22  12  6  2.

Their sum is 445. No missing position or failed reduction is counted
as a zero. In particular dropping the contributions involving radical
contractions would not give this certificate.

[Source](gd_source.rs): use the surjection from the 55 bivectors times
32 spinors onto I_3. Descend from the same polynomial as HIGH-GD.
On its 1760-dimensional **dual cover**, take compact highest vectors
and independent lowering words. The two end radical degrees have
types 16+128; the two middle degrees have 3(16)+2(128)+432, by
9 times 16 and (1+36+9) times 16 respectively. Check all 1760
pivots. Each input is an intertwiner out of this dual cover; choosing
an image of a highest vector determines its values on the words.
The zero choice on other summands is allowed.

Masks 0..15 are radical, 16..31 active. Write s(i)=(-1)^popcount(i AND 10).
On the residual Fock space use eight active creation operators
c(16+i), i=0..7, paired with c(31-i)=2s(i) times contraction;
radical contractions come after the eight active slots. This is the
active null term of [the old symbol](gd_slices.rs), since the
symmetric wedge coefficients are s(i). Its overall normalization
chooses k. For a compact elementary move i to l of coefficient a
on active spinors, the spin action contributes
-a s(l) c(16+i)c(31-l)/4 in local 0..15 indices. Its commutator
is the negative transpose action; the radical exterior action is
added separately. The short compact root flips bit 3 with sign
(-1)^(bit 4), the other three are adjacent swaps. [Preflight](gd_prepare.rs)
checks all eight simple moves against the 32 letters. The initial
same-sign long-root convention failed this control and is not used.

Highest images at radical theta degree k are in S tensor exterior^k(16).
The [Weyl counts](gd_multiplicities.log) for 16,128,432 use the
[compact character](gd_multiplicities.rs); for k>8 use the invariant
volume and opposite weight pairing. The highest systems are literal
raising equations. Equality of modular nullity with the characteristic-zero
multiplicity, and independent free entries, ensure the vectors lift:
a unit pivot block has the full rational rank. Likewise use the
cover multiplicities and the invertible word frame above. This is
why substituting the modular highest vectors proves a lower bound
on **characteristic-zero** rank, rather than merely finding spurious
modular invariants.

Use [row 1](row4224_1.tsv), descend by the pair root clearing bits
3 and 4, keep the distinguished index separate, insert each distinct
quartic letter j once, act by c(i)c(j), j first. The other evaluator
uses the finite root subgroup and the reversed order with its CAR
term. The coefficient of subgroup degree r and the r-fold descendant
differ by r!, a unit. These are output functionals only: no dense
orbit or presumed completeness of this detector is required.

## 3. Audit trail and limits

Rust 2021 optimized with overflow checks. [First block](gd_jet.rs)
at 5, [continuation](gd_next.rs) at 17,15,7,13 and first 35 columns
at 9. At k=7, type 3111 the first algorithm hit the block budget
before producing the next highest bank. The [sparse solver](gd_sparse.rs)
uses short rows and low incidence pivots under the same limit.
[Resume](gd_resume.rs) checks the 35-column prefix, omits it from
generation, completes 9 and computes 11. [Other counts](gd_complement.rs)
read the same banks for 3,18,4,16,6,14,8,12,10. All new highest
banks are used only after the size, weight, raising and independence
checks or the separate check at 5. The [bank hashes](gd-banks.sha256)
are relative to the gdjet scratch directory. [Verifier](gd_witness.rs)
uses the saved 938 columns, an alternate construction for the 33
columns at 5, checks output weight and count and takes reverse
row pivots on the transpose. It shares the cover and Fock conventions.
[Log](gd_witness.log) gives the nonzero pivot products, not
basis-independent determinant signs.

The retained [exploratory counts](gd_compact.log) include a discarded
44220 row: it is **not** 17160. The latter has weight 44222 from
x² b; the corrected count is in [gd_flag.log](gd_flag.log).
Neither is used in the rank bound. I and B in the exploratory
count-wise table are Euler differences, not individual nullities.

The actual strict free-image question at zero remains. This result
concerns the ordinary comparison, not 329273 (matched-image defect),
nor a change of the ordinary 583 origin cohomology. It uses no
rescaling of the ordinary +2 or raw -4 normal, and proves neither
a self-pairing nor full strict irreducibility.
