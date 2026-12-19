# A shared two-height test at 15 and 16

In [FREE-DELETION](FREE-DELETION.md), let g_j be the copies of the
transverse j-form G_j at absolute height 14, and v the copies of
V2=3311 at height 13. Use doubled coordinates and set

    rho = v - g2 - g3 - g4.

For a pure spinor top at 15, rho >= 0. For a scalar top at 16
with exactly two spinors and nothing else at 15, rho >= -1.
There is no restriction on lower packages in these implications.

## Spinor top

Use [SEVEN-HEADLINES](SEVEN-HEADLINES.md). T denotes top
multiplicity and Uj the transpose image of the forward first map
to grade j; Dj is the indexed dual kernel. On Uj the raised-slot
equation Fj holds; Dj is tested by occupied slots. This uses the
injective head pullback on the actual quotient, not a word grading.
The [exact lifts](ten_levi_lift.log) in [this convention](ten_levi_lift.rs)
index F by 0..4 and D by 5..9.

By [THREE-KERNELS](../compensator/THREE-KERNELS.md),
U0 lies in U2 intersect U3, and U0 + U4 = T*. The joint F023
nullities are one at each head 3111,3333. The first line satisfies
D4, which has zero intersection with T* by the dual grade-4 argument
of SEVEN-HEADLINES: its only possible line satisfies D0 too. Thus
dim U0 <= 1. The two exact F4 basis vectors on 3111 have vanishing
test lists {0,4,5} and {0,1,4,5} (rank 160/162); there is none
on 3333 (11/11). Hence U4 lies in D0 by the occupied test 5,
**not** by a 4-to-0 edge. D0 lies in U1 by the 0-to-1 transfer.
This puts U4 in F14, one line at 3111 and none at 3333; the
line fails both F2 and F3.

If dim T=2, then U2 and U3 contain U0 but cannot contain U4,
so both equal U0. Their kernels have nonzero intersection, contrary
to THREE-KERNELS. For dim T=1, nonzero U4 likewise forces U2=U3=0.
Therefore t=1, forward grades 023 with optional 1, indexed dual
0234 (F023 gives D1 and the nonzero 3333 reading fails D0,D2,D3,D4).

### Neither side can economize at 3311

At a unit label q the two Spin(7) copies of 21 in the forward
first image G2+G3 cannot be boundaries from the top S=1+7+8.
By exactness they inject into the actual two-letter image.
This image is a quotient of Alt2 S times S, with possibilities
V0,V1,V2,V3 only. A V3 coefficient must go through inner grade 3
(grade 4 is absent). It is skew on the last pair as well as
the first, hence totally alternating, impossible since Alt3 S
is V1+V2. V1 occurs at most once: before alternation the four
paths are 1,2,3,4; the skew space has dimension two by the two
outer-pair grades 2 and 3. Omitting inner 4 cuts it at least once
since the swap has a nonzero off-diagonal entry 35 on that path
([exact Gram](ten_flip77_z.log)). S has no 21; V1 has one.
So at least one V2 is required, even if grade 1 is present.

The dual needs two V2. Its nonzero 3333 pullback is the unique
degree-12 G1-annihilating functional there. On the two wedge
injections of V2 the [graph certificate](six-local/end77/graph-12.log)
gives (-2,0) and (0,-4) after ten more letters, masks 60152 and
60138. The maps are evaluated on different orbit vectors, but
a kernel relation between the injections would hold on **every**
orbit vector. Determinant 8 rules it out.

Use [SEVEN-SPARE-LIFT](SEVEN-SPARE-LIFT.md) on these images.
The mixed swap at V2 has rank two: all paths 2,3,4 on the dual
side and 2,3 on the forward side, with invertible 23 minor
(1 times -15 minus 25 in the scaled Gram). Grades 0,1 cannot
reach V2. In the perfectly paired spare quotients Ann(R)/L and
Ann(L)/R take grades 2,3,4 together, of total multiplicity

    (g2-2) + (g3-2) + (g4-1).

The V2 loops are nonzero on all three species by [PF-LOOP](PF-LOOP.md).
For clarity, reduced kernels lift by subtracting tensors on L or R
to kill the contraction literally. The mixed derivative then pairs
the two kernels to zero under the invertible block-diagonal loop.
The gains modulo the respective original images sum to at least
the displayed number. Both enlarged images are opposite-letter
killed, annihilate one another, and the mixed composite factors
through the annihilator of the enlarged dual image modulo the
enlarged forward image. This counts dimensions on opposite sides
of a perfect pairing, not a presumed direct sum of subspaces
from different duals. Thus v >= 2+1+2+(g2+g3+g4-5).

## Scalar top

There is one scalar by [SEVEN-D1](SEVEN-D1.md).
First suppose height 15 is (1+c)S, c>=1. By [DESCENT](../compensator/DESCENT.md)
the reduced c-1 spinors on each side require at least 2(c-1)
copies across grades 234 per side. In addition the mixed swap uses
one in each grade and the original two-letter images use one each
in 2 and 3 per side. Thus

    g2+g3+g4 >= 7 + 4(c-1),    g3+g4 >= 2(c+1),

the second bound by [FREE-1121](FREE-1121.md).

Now c=1. Use notation M,N,E,E',A,B of [SEVEN-THIRD](SEVEN-THIRD.md).
There is no first spare. The residual paired multiplicities of
Ann(N)/E and Ann(M)/E' are g2-3,g3-3,g4-1: subtract the mixed
image once and two pure images in 2,3 only. At the third layer
the two opposite mixed borders each have rank two at V2 and
the two pure third images each use at least one V2, as proved
there by unit-label injection and the disjoint-mask wedge.
For the spare gains use the **whole** 234 sum instead of G3 only:
all three PF loops to V2 are nonzero. Lift kernels modulo X(S)E
and its dual by subtracting tensors on E and E'. In the reverse
ordering the undifferentiated raising kills Ann(N); the remaining
derivative output is in M, annihilated by Ann(M). Thus the
same orthogonality works with all three species at once.
The mixed composite factors through Ann(B)/A, so

    v >= 4 + 2 + (g2+g3+g4-7).

Neither inequality uses a kinetic form or wave calculation.

