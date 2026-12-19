# With unrestricted support the lower bound rises to 1058

Under [the same ordinary metric hypotheses](../minimal_tower/edge641/PARENT.md)
the necessary total generic field rank after gauge is at least
**1058 × 65536 = 69,337,088**. No existence at equality is asserted.
We retain the [previous bound through 769](../minimal_tower/edge641/END770.md)
and examine only the new interval 770 through 1057. Write n for the
largest doubled first coordinate on the massive multiplicity. Read
[the package order](fresh.log) literally: indices 6 and 7 are the
symmetric and exterior 210 respectively.

## Preliminary eliminations

The [mixed derivative](TRANSVERSE-JET.md) requires a package with first
coordinate n-1. Thus 660 and the symmetric 210 are impossible. The
770 and 945 would each need at least the 288, too costly in this window.

At n=4 the 320 would supply vector tops: the top is d singlets and e
nine-vectors by 8 = 9 - 1, e the number of 320s. The next layer is
S times the top plus extra S copies, so there are exactly e copies of
the 128. Both X and transposed Y need **all e**. Otherwise take a
vector line whose 128 projection is zero. Its image is one S by
gamma multiplication. [The vector polarization](../minimal_tower/edge641/PARENT.md)
forces X to kill that entire copy, so it must be covered by X(q) of
the top for any unit q. Project back onto the copy. All vector inputs
together land in span{gamma_i q}, all singlets in span{q}. Dimension
at most ten cannot cover 16. Apply the same proof on the other side.
Their images annihilate, so e=0. For the remaining d copies of the 54
the top is d singlets; both sides need d copies of S. Thus c, the
number of 288s, must be at least d.

At n=3 the top is c spinors. Let A_j and C_j be the two kernels on
the grade-j multiplicity (X and transposed Y); write a_j,c_j for their
dimensions. By [the line test](THREE-KERNELS.md) A₃ and A₄ intersect
trivially: losing 4 requires 0 which requires 3. The mixed derivative
transfers **both** into the annihilator of C₄, by wedge from 3 and
by volume-dual wedge from 4 on the spinor square. These transfers
act identically on the multiplicity factor. Hence

    a₃ + a₄ + c₄ ≤ c,        c₃ + c₄ + a₄ ≤ c.

Let t,u be the numbers of exterior 210 and paired 252. The extra grade
3,4 multiplicities at the next height are t-u,u by restriction to
Spin(8): the extra 56 is grade 3 minus 2 plus 1 minus 0, and the paired
four-forms together are grade 4 minus that 56. Consequently
a₄+c₄ ≥ c-u and a₃+c₃ ≥ c-t+u by capacity. Thus a₃,c₃ ≤ u and
**t+u ≥ c**. No constraint at n≤2 is needed for the preliminary screen.

## Finishing the fresh list

[The inventory scan](fresh.rs) applies these cuts and the inequalities
on the full virtual lift (65,165,320 required, 55 allowed to reach -1,
all others nonnegative). It enumerates the 46036 suffixes after the
scalar and vector and intersects exact integer intervals for the scalar.
Only supports of size at least four are needed by [ADJACENT](ADJACENT.md).
The antisymmetric z in that note lies purely in grade 2, hence the
equivariant projection cannot introduce a symmetric 44. The new list
has 12 spinor-top cases and 264 singlet-top cases, none below n=3.
Here is the branching check needed for the projection below, for
**all 264** singlet-top records. After the vector exclusion, the
only package of doubled height 4 is the 54, with scalar top and
no odd heights. The only package reaching height 3 is the paired
288: in (10 minus 1) times the paired spinor its height 3 comes
only from the weight +2 of the vector times the height +1 spinor
pair, giving the two eights, hence S on the transverse torus.
The massive simple has first faces 1,S. Therefore

    W_(m-1) = S times d + S times c,

with no 128: there is no height-3 package with a 56 tail in this
range. This statement is about sources, not merely the targets
of the projected map. The independent label check enumerates through
doubled height 11: remove fundamental weights from any higher Dynkin
label until height 10 or 11 (each decrement is 1 or 2); Weyl
dimension is monotone and both boundary layers exceed the budget.


* Spinor: all have c=1, t=u=1, one grade 3 and at most one grade 1.
  At least one side loses grade 3; it must use exactly 124 by the
  [eight spinor masks](support_jet.log). It therefore misses grade 0,
  so the mixed transfer from 0 requires the opposite side to have
  grade 1 too. There is no second slot.
* Singlets: write d for the top dimension. Each two-letter image takes
  d copies of grade 3. Indeed if a linear combination misses this type,
  its triple words vanish by the [exterior cube rank](../minimal_tower/edge641/cubes.log).
  Its length-two image is nonzero: of the 16 independent first images
  at most d≤2 are X(q)-cycles. If nonzero it is a full copy of the 36
  consisting of cycles, so it must be covered by X(q) on all of W_(m-1).
  But projection to this copy factors through **one** S for fixed q:
  every source S gives the same skew bilinear up to scale. Its rank is
  at most 16. This contradiction proves injectivity on the multiplicity,
  also on the transposed side. The same argument with 36 and 84 exchanged
  applies. The [mixed swap](../minimal_tower/edge641/PARENT.md) needs a
  further d copies of every grade since the top is trivial on Spin(9).
  Grade 3 capacity is d+c+t-u. In the list t=u, so c ≥ 2d. This leaves
  only d=1,c=2 with t=u=0.
* For these 92 cases the second descent has exactly three grade 3 and
  two grade 4 copies. The S times S contribution is c of each, the
  exterior square of S contributes d grade 3, and N₂ adds neither:
  only scalars, eights and 28s occur on the transverse torus. Choose
  the spare S called Z in [END770](../minimal_tower/edge641/END770.md):
  it complements the first image L in the joint kernel of raising. Its
  grade 3 output lies in X(S)L, since enlarging on that side cannot use
  a fourth slot. Change section by L to clear it. If Z now has no grade
  4 either, project the first normal identity back to Z along L and a
  complement. The X(q)F(q) term lands in L. At least three grades are
  necessary by the [profile minors](../minimal_tower/edge641/channels.log).
  These must be 012. But the resulting singlet projection kills X(S)L
  and the singlet test in END770 forces grade 3. Thus a grade 4 is
  necessary on each enlarged side. Neither original side has one at
  length two, since its input is skew. Together with the mixed swap
  this needs three copies, not two. The enlarged rank inequality applies
  since each enlarged source is killed by all opposite labels; see
  [the independent rank argument](../minimal_tower/edge641/WINDOW.md).

This exhausts the list without constraints on the number of parent
fields or a hypothesis about their generator types. It does not impose
the ordinary vertex data on an arbitrary theory solely because it has
256 wave states.
