# A strict free deletion needs at least five transverse types

Under [FREE-DELETION](FREE-DELETION.md), let N surject onto a nonzero
T-free C by an even Spin(11)-equivariant map commuting with the 32
charges. No grading or choice of kinetic pairing is required. At
non-null momentum write C = F tensor X with F the Clifford simple.
**X must contain at least five distinct Spin(10) types, counting
each conjugate pair once.** Multiplicities are unrestricted here.
This is a constraint on a discarded quotient, not the retained wave.

[SUPPORT-FOUR](SUPPORT-FOUR.md) excludes smaller supports and
[FOUR-LISTS](FOUR-LISTS.md) reduces size four to ten cones. The
two-branch refinement is not needed. Screening individual charge
arrows gave no exclusion (exploratory [top](ten_charge_reach.log)
and [child](ten_charge_children.log) counts). Instead impose the
bracket on both directions simultaneously.

## Two heights

Use doubled orthogonal weights. Let n be the largest first coordinate
of X. Write T0, U for the two highest spaces of the vertex of C,
at heights n+8, n+7. They are Spin(9) modules. On the common Spin(8)
torus, F contributes one top line and then the two half-spin eights
(take the sixteen exterior generators and change one occupation
from maximum). These are the restrictions of 1 and the 16 S. Therefore

    P = S tensor T0,    U = P + Delta,

where T0 and Delta restrict to the tails of labels with first coordinate
n and n-1 respectively, with multiplicities and both last signs when
distinct. Heights within one Spin(10) type differ by even integers.
Restriction is injective on characters. Delta may be virtual.

Write X0:P -> U for lowering, Y0:U -> P for raising, with the charge
label collected in the output on the second map. Put A=ker X0 and
C'=ker Y0^t in P and its dual. The [mixed derivative](../compensator/TRANSVERSE-JET.md)
applies directly: the quotient is free, so the differentiated
brackets hold on the module itself, without any cover error.
Y0 X0=0 and the transverse differential is
Y'_i X0 + Y0 X'_i = gamma_i tensor 1 up to common nonzero scale.
For each transverse type R use subscripts for multiplicity spaces:

    dim A_R + dim C'_R >= dim P_R - Delta_R,
    C' annihilates (gamma_i tensor 1) A for every i.               (1)

The first statement counts ranks of X0 and Y0 type by type. In
particular an invertible multiplicity transfer R -> L and its
transpose imply, when dim P_R = dim P_L, that Delta_R + Delta_L
is nonnegative. The two cross sums are each at most dim P_R.

Six lists (2,3,4,5,9,10 in [the ray log](ten_four_rank.log)) lack
height n-1 in X. They violate dim U > 16 dim T0: equality in the
mixed derivative forces every gamma_i A to equal im Y0, so A is
stable under the even Clifford algebra End(S) on the first factor.
Single-sign normal derivatives make lowering injective for each
unit label and raising onto, ruling out both nonzero A=S tensor T'
and A=im Y0=0. This uses nonzero T0.

## Transfers with more than one top type

Let G_j be exterior degree j of the nine-vector (0 through 4).
Let H_j have doubled weight (4,2,...,2,0,...) with j nonzero
coordinates. Set Z=3111 and W=3311. In S tensor Z the G_j and H_j
each occur once for j=1,...,4, with no other terms. In S tensor W
these same types occur once for j=2,...,4, with further types
starting with 44. This follows by adding the sixteen spin weights
and keeping dominant sums. In S tensor S only the five G_j occur.

Here is a normalization-independent nonvanishing calculation. For
T'=Z or W give S tensor T' the compact invariant metric with
self-adjoint unit gammas. Let b(j,L) be the sum over the nine axes
of squared Hilbert-Schmidt norms from G_j to L of gamma_i tensor 1.
These numbers are symmetric on interchange. From G_j the only
possible outputs are the previous grade (when present), the next
grade (itself for j=4 by volume duality), and H_j, by tensoring
with the vector. Use Casimir c(lambda) = (lambda,lambda+2rho) in
ordinary units. Then

    sum_L b(j,L) = 9 dim G_j,
    sum_L c(L)b(j,L) = (5 c(G_j) + 4(c(S)+c(T'))) dim G_j.

Indeed summing conjugations by gammas acts by 9 on scalar terms
and 5 on spin bivectors, hence by 5 on the cross term of the
tensor Casimir. Here c(S), c(Z), c(W) = 9,18,25;
c(G_j)=j(9-j), c(H_j)=c(G_j)+10. Starting at the minimum grade
with no previous term gives two equations for two unknowns at
each step. In particular

    Z: b(1,G2)=63/2, b(2,H2)=297/2, b(3,H3)=297, b(4,H4)=2079/5.
    W: b(3,G4)=168.

All are nonzero. These statements refer to the map on the S
factor, not the total rotation.

## The other four lists

* (7,4,3,1): T0 is s>0 copies of S. Delta comes from the Spin(8)
  two-form and vector so has zero coefficients at G3 and G4.
  On either side the pure S kernels at grades 2,3,4 are in direct
  sum inside the s-space by [THREE-KERNELS](../compensator/THREE-KERNELS.md).
  Left Clifford multiplication transfers both grade 3 and grade 4
  into grade 4 by nonzero maps identical on copies. Thus
  dim A_3 + dim A_4 + dim C'_4 <= s. By (1) this forces A_3=0;
  switching sides forces C'_3=0, contradicting (1) at grade 3.

* (28,27,15,8): T0=sS+zZ where z is the 28 count and s the 27
  count minus z. Delta=a(G3-G2+G1-G0) for a>0 the 15 count.
  This is the Spin(8) three-form by branching. Nonnegativity at
  G0 in U forces s>=a. Fix j=2,3,4. At H_j the two kernels have
  combined dimension at least z by (1). Project the two G_j
  kernels onto the z-space and its dual. Their projected dimensions
  sum to at most z: each projection annihilates the opposite H_j
  kernel by the computed nonzero transfer, which acts identically
  on Z copies and has no S contribution. Consequently the pure S
  intersections at G_j have combined dimension at least
  s-Delta_(G_j). Summing gives at least 3s since these three
  Delta coefficients sum to zero. But the direct-sum lemma on each
  side gives at most 2s. This allows arbitrary mixing of S and Z
  channels and uses the lemma only on pure S lines.

* (28,27,18,17): the ray fixes equal multiplicities within each
  consecutive pair. T0=zZ and Delta=a(H2-G2) with z,a positive.
  Indeed H2 restricts to 4200+4000+2200+2000 and G2 to the last
  two. The G1,G2 transfer is invertible on multiplicities while
  Delta_1+Delta_2=-a, impossible.

* (29,28,20,19): both rays fix equality within each consecutive
  pair. T0=zW and Delta=a(H4-G4), z,a positive, by interlacing
  (both signs of 4222 plus 4220 for Delta). The G3,G4 transfer
  contradicts Delta_3+Delta_4=-a.

## Exact checks and limits

[Branch and Casimir check](ten_topfour.rs) reads the literal four
indices and all cone rays, inverts Spin(8) branching and computes
the [seven norm rows](ten_topfour.log) scaled by 1920.
[Independent blade construction](ten_top_blades.rs) realizes
S tensor S as Clifford blades modulo volume=1. Embed each G_j
by exterior coproduct with r=1,2 indices on the auxiliary exterior
factor. Project the right S times that factor to Z or W by killing
Casimir 9 or 9 and 18 respectively. The cross term for the right
dual spin action is right multiplication by gamma_i gamma_j times
the auxiliary rotation j to i. Check every projected vector is
nonzero and has the claimed Casimir. For each left gamma the mask
determines the only possible exterior output up to complement;
project onto it by inner product. The residual squared norm is
the hook term. [All 4509 products](ten_top_blades.log) reproduce
the first calculation. Reversing the cross-term sign fails.

This strict-quotient test leaves larger supports and other gauge
presentations open. It does not change the 256 nonzero-null waves,
ordinary 583 origin cohomology, 329273 matched-image defect, or
ordinary +2 versus raw -4 normalization.
