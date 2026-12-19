# The two generic summands meet at the branch

For [STRICT-DECISION](STRICT-DECISION.md), outcome irreducible holds only for the saturated criterion over rational T, and the same note shows the selected module cannot be ordinary supergravity through zero while every ordinary-vertex model is saturated-reducible.

## A. Which splitting?

T = Q[p] in eleven momenta, r = p² = -4δ in the marked convention.
Take B = T[u]/(u²-r) with Spin fixing u. Take the joint action of
all charges and Spin, and the actual M -> S of [ACTUAL117](ACTUAL117.md).
This is **base change of these lattices**, not their replacement by
a direct sum with the same generic fibre.

* Over Frac(B) there are exactly two proper nonzero joint summands,
  each of rank 36,700,160, absolutely simple generically. Thus no
  absolute simplicity. Each yields a proper saturated polynomial
  submodule over B. The only matched componentwise saturated subpairs
  are those two, zero and the whole pair.
* **No regular equivariant splitting** of the field, the equation
  lattice or the matched pair on B through the nonzero branch.
  Already over the branch DVR the generic projectors do not preserve
  these lattices. Here equivariance includes the generic stabilizer.
  This is not a prohibition on projectors after dropping rotations.
* There are proper full-rank submodules even over T, and proper
  invariant subspaces on geometric fibres. Neither refutes the
  saturated statement over rational T.

## B. Review of the matched proof and its extension

[Matched proof](../../p05_117_matched_saturated_irreducibility_20261209.md),
[punctured comparison](../../p05_full32_standalone_117_punctured_null_review-20261208.md),
[marked vector](../../p05_full32_standalone_117_irreducible_wave_carrier-20261205.md),
[discriminant](ACTUAL117-CHECKS.md).

Over Q(δ) the norm shell is homogeneous after faithfully flat
extension. Pulling a linearized sheaf back along the orbit map
trivializes it with its pinned fibre. This also works for a
subsheaf and its quotient, so taking this fibre is exact **on the
equivariant shell**, not generally on the vertex. In a geometric
frame the charge algebra is a full matrix algebra of size 65536.
Its implementer on the simple has no character ambiguity for Spin(10).
In the commuting multiplicity the only spinorial D5 labels at
4C₂=117 are (3,3,1,1,±1), doubled. Each restricts to Spin(9)
as 128 + 432. The remaining Clifford simple after active removal
is 44 + 84 + 128, so each sheet has just one compact invariant
line per copy at this step. A single nonzero compact vector therefore
generates at most one copy per sheet, even in a repeated isotype.

The transverse discriminant has the class of r in the pinned split
convention (signed determinant in dimension ten, equivalently the
archived root of -δ). A rank-eleven quadric is prime, so odd
valuation interchanges orientations, also after completing the norm
trait. The diagram involution exchanges these unequal labels. Hence
the nonzero rational mark generates both. No rational intermediate
sum descends. On adjoining u each isotypic **projector** descends:
its image and kernel are separately fixed by all remaining descent
maps, as the diagram action is now inner. This argument does not
assume a rational choice of a basis of spinors. The arrow is a generic
isomorphism. Generic matching fixes the equation summand from the
field summand; without matching, (0,S) would already be an exception.

On an integral base a saturated submodule of a torsion-free module is
its intersection with its generic span: clear a denominator and use
the torsion-free quotient. This proves the matched assertions, including
uniqueness, without invoking base change of a kernel at zero. The same
argument on the reduced cone applies to the matched cokernel: it
embeds into its hull there, and its generic active fibre is a single
simple. For the embedding, r kills the cokernel off zero by Smith,
and the cokernel has depth at least one at zero by reflexivity of
source and target. Thus no finite-length submodule; neither the
image under r nor cone torsion can survive, since each is supported
only at zero. This does not identify the cokernel with its hull.

### Why the projectors fail

B is a domain (nonsquare r), finite free over T, regular away from
the origin by the gradient of its equation. Base change preserves
torsion-freeness here: tensor the injection into the generic space,
whose base change is a vector space over Frac(B). For A = M or S
write A₁,A₂ for the intersections of A_B with its two generic
summands. They are coherent, equivariant, charge stable and exchanged
by u -> -u. Localize at (u), a DVR. Both quotients are free there, so
both intersections inject after reduction, each with half the rank.
But the deck involution of A_B is the identity modulo u. Hence

    image(A₁ mod u) = image(A₂ mod u) inside A_B mod u.

Their common image is a half-dimensional subspace, **not** a direct
sum of two images. In particular A_B/(A₁+A₂) has length at least
36,700,160 at this DVR by reduction. A regular idempotent has
saturated image and kernel and would force the two distinct generic
summands to reduce complementarily, impossible. The same obstruction
persists on further DVR extensions of this lattice, since each inclusion
already splits as bare modules. A projector regular at any branch point
would be regular at the branch generic point.

The half-space result holds everywhere on the punctured geometric
branch: the nonfree loci of the torsion-free quotients have codimension
at least two, whereas every nonzero orbit on B has codimension one.
For clarity, away from the branch the projectors extend on the
non-null bundle: on a normalized shell use the two stabilizer projectors
and homogeneous transport. To see that the same two types persist at
each norm, restrict to p=u p₀, p₀²=1. After an étale square root of u,
normalize all charges by its inverse. Fixed matrix units split off
the constant charge factor and the constant Spin(10) multiplicities
are locally constant by reductivity (isotypic projections on a bundle).
Changing the charge normalization sign is implemented by chirality,
which commutes with Spin(10). Descent preserves the two projectors.
Geometric non-null fibres thus split jointly. Rational special fibres
with nonsquare discriminant need not. At nonzero null momentum even
the ordinary wave kernel alone is proper and nonzero; it is not the
half-space. At zero the positive exterior ideal of charges gives a
proper stable image by nilpotence if nonzero; if zero, the charges
act trivially. Both spin signs occur there since both generic signs
occur and Nakayama applied to the central-sign components preserves
nonvanishing. Either sign is then proper and invariant.

Over T, r^j M for j>0 and m M for the vertex ideal m are strict
proper invariant full-rank submodules by torsion-freeness and local
Nakayama. The former vanish in the ambient null fibre; the latter
are unchanged on the puncture. Both have torsion quotient. Multiplying
both terms gives the corresponding unsaturated matched examples.

### Wave on the two intersections: a smaller residual test

This paragraph additionally uses the [ambient count frame](../../p05_117_transverse_restriction_20261212/regular/ambient/README.md)
and the [four floors](../../p05_117_transverse_restriction_20261212/regular/ward_residue/README.md).
Work after a constant phase extension with t²=δ, so t is a unit
multiple of u. Identify the field with F=DM in S on the trait.
Remove the regular active matrix factor, then take corrected compact
invariants. Both operations are exact here (matrix units and compact
isotypic projection) and commute with reduction. There are two
reference lines, odd v and even w under raw count reflection.
These are **not** the sheets. Normalize w so the sheet lines are
v+w and v-w: reflection exchanges sheets and the invariant in each
is unique. The count frame is constant after undoing T_t, multiplication
by t^j in count j. Indeed it identifies the cyclic spaces and takes
the normalized mixed rotations to their reference action, fixing the
two labels up to one simultaneous relabeling.

On the odd line the primitives in S,F are respectively
t^-5 T_t v and t^-3 T_t v. On the even line the primitive is
t^-h T_t w in both, where h is the least occupied count of w.
It is even and 0 <= h <= 4 by the plus X floor. Raw parity prevents
cancellation. Thus on either sheet the primitive exponents (written
as positive pole allowances) are min(5,h) in S and min(3,h) in F.
The entire sheet cokernel injects into the full one by intersection.
The latter is the single active wave times the length-two ring,
after ramified base change. After active removal the compact action
on this length-two module is trivial, by base change from δ=0.
Thus the invariant calculation detects **all** of the sheet cokernel.

* h=0 or 2: both restricted arrows are units on the trait.
* h=4: both have 256 simple t factors, not t² factors. Both field
  reductions then contain the same 256 wave in the ambient field
  fibre. This does not give two independent waves.

No case gives a whole unramified normal comparison on one sheet by
itself. Which case occurs is not asserted here. In particular the
regular **reflection** splitting under only the transverse group
does not settle this question about **geometric** sheets.

## C. Checks run

[Exact Rust reader](sheet117/src/main.rs), [output](sheet117/check.log).
The pinned archive digest is a1aaca4d6aa10ded43b91defa7cf41d15c1452198572dfa43e122e7bee8bcf3f.
The extracted witness digest is 536678635608d77762935a21dca7247a47f5bf1c54869dc598e9b7d5291ae3b0.
Over arbitrary precision rationals the 128-entry single117 vector
passes all 140 equations of T_matrix z=32z, H₁z=0 and all 15
H₀(z-w_wave)=0 equations, with one nonzero RHS. Exact elimination
gives eigenspace dimension 25 and restricted constraint rank 14.
This is not the mixed v117 column. Direct D5 Weyl enumeration in
odd doubled coordinates gives the stated pair (the first summand
a(a+16) already excludes a>11), and the three conditional count
orders agree. These checks take the marked matrix, gauge comparison,
compact interpretation and Smith data as inputs. They are not a
fresh gauge reduction or a determination of h.

Replay here with a fresh build directory and cached crates:

```sh
set -eo pipefail
tmp=$(mktemp -d)
cargo build --locked --offline -j1 --manifest-path sheet117/Cargo.toml --target-dir "$tmp/split117"
a=../../p05_full32_standalone_117_irreducible_wave_carrier-20261205.tar.gz
( tar -xOf "$a" matrix.json.gz | gzip -dc; tar -xOf "$a" 117-explicit-copy.json order0.json;tar -xOf "$a" actual-wave-in-frame.json.gz|gzip -dc ) | "$tmp/split117/debug/sheet117" | diff -u sheet117/check.log -
```
