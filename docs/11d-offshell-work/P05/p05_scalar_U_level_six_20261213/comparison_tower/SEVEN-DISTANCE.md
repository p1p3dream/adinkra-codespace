# Two distance tests and a short hook

Continue [SEVEN-CAR](SEVEN-CAR.md) under the same strict
free-deletion hypotheses. Three seven-package supports remain.
All statements concern the full positive supports, not all their
faces. [Character check](ten_distance.rs), [ledger](ten_distance.log).
Weights are doubled transverse coordinates.

## A two-step identity

Use [SIX-GRID](SIX-GRID.md). On a pure line of a top type T,
on either side, the normalized return A in End(S tensor T)
has symmetric label part I and vanishes on absent channels.
Gamma conjugation B has eigenvalues 5,-3 on the skew part and
9 on the identity. Consequently

    (B^2 - 2B - 15) A = 48 I.

A channel at distance three from every possible first image
makes the left side zero there: a gamma block moves by at most
two in doubled coordinate L1 distance. This uses only the
vector selection rule; there is no cancellation assumption.

For 49,48,45,44,30,29,20 the only ray has seven ones. On the
pure 4220 top all first capacities equal its multiplicity except
3331. The loop at 5111 and the connected tight chain
3111,5111,5311,5331 with 3311 adjacent to 3111 give common
complementary kernels. Thus one side has a nonzero line with
only 3331 available. Use the identity at 5111.

## How to propagate through a shared channel

For 30,29,28,23,22,20,19 let a=x30, b=x29-a, U=3331 and W=3311.
The top is a U plus b W. The 2222 loop on both species requires
capacity at least a+b. Two of five rays have strict deficit
and none has positive surplus, so only the other three can occur.
On them all channels are tight except possibly 4422.
Use [universal edges](ADJACENT-BLOCKS.md) and [loops](PF-LOOP.md).

For clarity write K for the forward kernel on multiplicities and
C for the annihilator of the dual kernel. At any tight vertex
dim K >= dim C by the zero product. An invertible transfer from
i to j sends K_i inside C_j. Both directions along a tight edge
of equal feeder sets force equality of dimensions and of those
inclusions. All transfers act by nonzero scalars on each shared
species, not necessarily the same scalar on different species.

The U-only vertices 4442 (loop) and 4440 have K=C=A on U.
The shared chain is 4420,4220,2220,2222,4222 with a loop at 2222.
Go from 4420 to that loop and back. Alternately use the forward
inclusion equality and the inverse of the reverse equality.
This odd walk identifies C at 4420 with a species-diagonal
invertible transform of K there. Across the 4440 to 4420 edge,
C at 4420 contains pure A and K projects into A on U. Thus K
contains pure A as well and splits with precisely that U part.
The splitting propagates along the shared chain. A nonzero U
line on one side (use the dual if A=0) now misses every U
channel except 4422. Apply the two-step identity at 2220.

## A short hook is impossible on either side

For 48,47,44,43,32,28,27 the top consists of t=x48 copies of
T=4200 and g=x44-t copies of G2. The three rays allow g=0
even for full support. The 5311 slot has t copies and is fed
only by T. The 3311 slot has t+g and is shared. Both have loops.
Their connecting edge inserts the 5311 kernel into 3311 and
projects the latter kernel into the former as above. On T this
gives common complementary kernels. Thus some T line on one
side uses only 3111 and 5111. No claim about the torus weights
of 5111 is needed.

Write T as symmetric-first-pair tensors T_ij,k with cyclic sum
and traces zero. This has dimension 405-165-9=231. A universal
short map on spinor v has symmetric traceless output

    P_ij = sum_k gamma_k v T_ij,k.

Its target is S times the traceless 44, precisely 3111 plus
5111 by the spinor rule, each once. Both are hit: on
T=e e f - (e f + f e)e/2 with perpendicular null e,f, choose
gamma_e v=0 and gamma_f v nonzero. The result is a nonzero
gamma-traceless output (5111). On v with gamma_e gamma_f v
nonzero, gamma trace reads a nonzero multiple of
e times gamma_e gamma_f v. Thus any short map is obtained by
postcomposition, including maps into many copies.

A functional on the two-letter span pulls back to matrices
D_ij symmetric and trace-free in i,j, with sum D_ij gamma_k T_ij,k
skew in the spinor labels for every T. In orthonormal axes,
expand D_ij in the basis gamma_M gamma_i gamma_j for **all**
256 masks M of grade at most four. For fixed M the coefficients
x_ij are antisymmetric off diagonal, with sum x_ii=0. For a
fixed index triple distinct M give independent blades: multiplying
by a fixed Clifford word permutes the mask basis up to signs
and volume duality. The following are necessary equations:

* For i<j<k the two independent cyclic differences give
  x_ij=-x_ik=x_jk if the size of M xor {i,j,k} is 0 or 1 mod 4.
* For fixed k the repeated-direction reads D_ii gamma_k minus
  D_ik gamma_i must agree in symmetric part for all i distinct
  from k: subtract two such hooks to remove trace. Thus x_ii+x_ik
  is constant in i if the size of M xor {k} is 0 or 1 mod 4.

The [row calculation](ten_48_pair.rs) over 65521 gives nullity
upper bounds by grade [8,9,1,1,0](ten_48_pair.log). Permuting
axes covers all masks, so the dual of the actual two-letter
span has dimension at most 8+9 times 9+36+84=209.
Any redundancy in the matrices only weakens this bound.

A unit label injects on the top, so the first image on this
line must include 5111: 231 exceeds 128. On that full 576-copy,
the next unit action has kernel consisting of boundaries from
the top. Their projection has dimension at most 231: the
intertwiner from T is unique and G2 cannot feed 5111. Thus at
least 345 dimensions occur in the two-letter span, impossible.
This reasoning works also on the indexed dual and needs no
freeness over the exterior algebra. In particular no decision
depends on the preliminary 48 unit-frame or torus calculations.
