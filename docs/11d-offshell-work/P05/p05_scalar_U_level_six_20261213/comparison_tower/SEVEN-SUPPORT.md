# A strict free deletion needs at least seven massive types

Under [FREE-DELETION](FREE-DELETION.md), let N be the ordinary incoming
module before equations and let N -> C be a nonzero even, strictly
32-charge-equivariant, Spin(11)-covariant surjection with C free over
the characteristic-zero local momentum ring at the origin (or its
completion). Then the generic Clifford multiplicity of **C, the part
to be discarded**, has at least seven different Spin(10) packages,
grouping the two last signs as in the inventory.

No grading on C, kinetic form, wave test or cutoff on derivative order
is needed here. The [dimension floor](FREE-1121.md) is separate.
This is not a construction, nor an exclusion of arbitrary supports,
nonfree gauge presentations, or proof of strict off-shell irreducibility.

## The final face

[FIVE-CORNER](FIVE-CORNER.md) covers smaller supports.
[SIX-SCREEN](SIX-SCREEN.md), [SIX-LATTICE](SIX-LATTICE.md),
[SIX-GRID](SIX-GRID.md), [SIX-SINGLET](SIX-SINGLET.md),
[SIX-FACES](SIX-FACES.md) and [SIX-PLANE](SIX-PLANE.md) leave
45,44,28,27,19,18. The [corner proof](six-local/mixed19/DECISION.md)
forces x45=x44=x19=x18=t>0. Throughout, M=C/mC; words act in the
exterior algebra at zero momentum. Length means the image M[l] of
words of exactly that length on a fixed equivariant lift of the head.
Different images need not be disjoint. Each is invariant under Spin(11)
and charge action sends it into M[l+1]. The head is a quotient of
Gamma_3, itself a quotient of the symmetric spinor cube. Hence head
height on four axes is at most 12. These are the only length conventions
needed in the corner proof. See [FOUR-BRIDGE](FOUR-BRIDGE.md) and the
[neighbours](ten_four_graph.log).

Use maximum heights on the first three, four and five doubled coordinates.
Their highest weights refer to the **same** isotypic multiplicity spaces
of M. At a maximum, or one below, every non-Levi negative root lowers
height by at least two, so each relevant irreducible contributes just
its Levi top. For a charge edge between two such tops the reduced
multiplicity matrix is the same up to nonzero normalization in either
description whenever the indicated extremal step occurs in both.
Indeed in a nonzero trivalent projection label tensor source -> target,
the target highest coefficient has a nonzero read on the highest source:
generate the source by lowerings, moving them onto the label since a
lowering on the output cannot contribute to its highest coefficient.
The label weight is the difference and its space is one-dimensional.
This argument applies to a maximum with zero-height labels as well.
All relevant edges are multiplicity one on irreducibles by the minuscule
rule. In particular equality of multiplicity images is unaffected by
different choices of nonzero edge scalars.

## Three-coordinate derivative and head test

At height 22 take A=3 of SL(3), S=4 of Spin(5), V=5. By the
[layer table](six-local/mixed19/faces.log) the top is t copies each of
Sym^2 A x V and Alt^2 A x V. At 21 we have the product with A x S,
plus x28 copies of the hook 21 times S only (here 21 is a partition).
In particular the hook times 16 in S x V is tight, with capacity 2t.
The symmetric cube and alternating cube are tight in both spin types.

Use indexed duals for the transpose of raising. On the dual the entire
symmetric cube vanishes by FOUR-BRIDGE as extended in the corner proof.
For each a,b independent in A, the joint map from S x V times all
symmetric multiplicities sending s,v to X(b,s)(a^2 v) is injective
there: differentiate against X(a,u), which kills a^2 v, and vary u
in the nondegenerate symplectic pairing. Thus the dual hook-16 kernel
D has no pure symmetric vector. We show **D=0**.

* Mixed. A kernel pair with both entries nonzero selects one line
  of each kind. Write [a|bc] for a letter on a symmetric top and
  [a|b^c] for the alternating version. On the 16 the identified hooks
  give, absorbing the nonzero relative scalar into the second line,

      2[a|bc]-[b|ca]-[c|ab]+[b|c^a]-[c|a^b]=0.

  Both embeddings are symmetric in b,c and have zero cyclic sum.
  Together with the full symmetric cube relations, the polarized
  first-layer equation of SIX-PLANE forces X(0,s0)(01 v02)=0.
  Here 0,1 are distinct A indices and v02=s0 wedge s2 in the
  primitive two-forms, Omega_01=Omega_23=1. But the symmetric cube
  relation makes this -1/2 times X(1,s0)(00 v02), nonzero by injection.
  [Integer elimination](ten_mixed_relation.log) grows 328 relations
  to 456 and reads this particular vector. The [independent check](ten_triangle_check.rs)
  needs just two A axes, using 16 independent tensors s x (s wedge r)
  with Omega(s,r)=0 instead of a contraction kernel. Direct polarization
  gives [0 = -1](ten_triangle_check.log) on prescribing value one.
  The two negative controls there omit diagonal alternating relations.

* Pure alternating. Such a dual line at [8,8,6,2,0] could never reach
  the dual head. Move negative-height labels to act first, hence zero.
  There are at most four +3 labels. For the +1 labels take the exterior
  module on A x S generated by Alt^2 A x V, imposing just the missing
  hook times 16. [Exact dimensions](ten_alt_length.log) in degrees
  2,3,4 are 63,24,0: ranks 927,3276,7425 on 15 times the corresponding
  binomials on 12 letters. Use **only** the dimensions from this log:
  the optional last-two-weight display used a non-symplectic ordering.
  [Separate weight check](ten_alt_slice.rs) uses opposite pairs 01,23
  and the traceless endomorphism model for the hook. At degree three
  the [955 slice](ten_alt_slice.log) has four weights, one spinor.
  This accounts for all 24 dimensions: an SL(3) constituent reaching
  955 dominates it and has dimension at least six, with equality only
  for this highest weight at this central degree. Equivalently the
  coordinate permutations already give 12 dimensions, and the root
  strings through 775 supply the other 12. Thus degree three is
  precisely 955 times S, not a second summand at 775.

  The head has each coordinate at most three and only odd coordinates.
  To drop from height 22 to at most 9 requires four +3 letters and
  either one or three +1 letters. Four +3 letters subtract (4,4,4)
  with trivial Spin(5) factor. In degree three the first coordinate
  of the highest weight would still be five. In degree one only
  777 can reach 333, with spin factor 4 or 16. But the 333 head
  comes from Sym^3 S, irreducible of dimension 20. Neither survives.
  This contradicts generation by the head: a nonzero dual vector
  must read some word on its lift.

Now the dual hook-16 map fills its capacity, so the entire forward
hook-16 vanishes (raising after lowering is zero). No forward
alternating-cube kernel is possible. By the tight mixed derivative
on this whole cube, its kernel factors as S x V times a multiplicity
subspace, by generation of End(S) by the even transverse Clifford
products, as in THREE-FACE. A missing line would then miss the
alternating hook-16 **and** this whole cube. The top equation gives
ten contradictory coordinates [mask 001010](ten_tangent19.log).
[Independent integer check](ten_triangle_full.log) includes the
diagonal differences in the traceless hook, ruling out coordinates
30 through 39 by unit contradictions. One is enough.

## Translate to the four-coordinate face

Here the labels are L=6 x D1 of Spin(6) x Spin(3), with Dn of
dimension n+1. The [complete table](ten_cross19.log) includes all
changes from package 19, in particular the 15 D0 and both 15 D2
copies per t. The previous three-coordinate statements give

    64 D1 -> (84 D0, bar45 D0)       joint isomorphism on copies
    bar45 D0 -> bar10 D1             isomorphism on copies.

Indeed 97531 is the common hook-16 slot, with targets (10,6,6,2,0)
and 88620. The alternating cube times 16 is 77731. The corner proof
gives 20 D2 (88442) -> 64 D1 injective with image the kernel of
the arrow to 84. Consequently the ordered multiplicity product

    20 D2 -> 64 D1 -> bar45 D0 -> bar10 D1

has rank t.

## Five-coordinate constraint and the opposite answer

On the five-coordinate face [the shared graph](six-local/graph19/REFINEMENT.md)
uses the two tops 95553 and 77553. The shared 175 at 86642 has
capacity 2t. Both kernels are graphs of isomorphisms, so the two
forward multiplicity images coincide, of dimension t. In the
four-coordinate face these are exactly

    10 D3 -> 15 D2 <- 6 D3.

The only intermediate for either source to reach bar10 D1 in two
letters is that 15 D2. For the 10 source the two-letter word is
zero: Alt^2 L = (15 x D2) + (Sym^2 6 x D0), and D0 cannot take
D3 to D1, while 15 is absent from 10 x 10 = 35 + 45 + 20.
This is a statement about an alternating word. On **ordered**
inputs the composite of the two nonzero irreducible projections
is onto, by surjectivity at each stage. Thus the multiplicity
product must vanish, not just its alternating projection. The
shared image now gives the same vanishing for the 6 source.

Start at highest D2 in 20 D2. A positive doublet letter lands only
in 6 D3, so every triple to bar10 D1 containing such a letter is
zero by anticommutation. With all three negative the result has
weight -1 in D1 and raising kills it by the preceding vanishings.
It too is zero. Equivariance gives zero on the entire starting type.

Finally regard that zero map on **ordered** L tensor L tensor L
tensor 20 D2. First restrict L tensor 20 D2 to its 64 D1 summand
by an equivariant section. With the next letter restrict L tensor
64 D1 to bar45 D0. This removes both 6 alternatives and both
15 alternatives, including 15 D0 with identical spin coupling.
There is no cancellation through other paths. The remaining
irreducible maps are onto, while their multiplicity product has
rank t>0, a contradiction.

[Full ordered audit](ten_ordered19_full.log) uses Pieri on the
unrestricted tree, including types absent from M. Out of nine paths,
Spin(3) alone keeps three. Write C1,C2 for four times the SL(4)
Casimir after one and two steps, with roots of square two, and n
for the second Spin(3) index. The nested selector

    (C1-20)(C2-32)(8-n(n+2))

reads 10240 on just the specified path and zero on all others.
The spin factor is required on this unrestricted tree. The
[actual face](ten_cross19.rs) has six paths. No assumption that
the exterior cube splits by intermediate types is used.

This excludes the last size-six support at all multiplicities.
It changes none of the separate counts 256 for the nonzero-null
wave, 583 for the ordinary origin, or 329273 for the matched defect.
