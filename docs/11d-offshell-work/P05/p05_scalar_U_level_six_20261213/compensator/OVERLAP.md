# A shared 84 forces a specific spinor mask

Continue the [coupled boundary](COUPLED-TOP.md) in the case with
Z mask 20. Orient it on the X side (otherwise transpose and exchange
the labels). Its first image B is 44+84. For every unit q, X(q) maps
Z bijectively onto B. Consequently H(q) maps B into Z, by
H(q)X(q)=I on the top. X(q) kills B. These statements extend linearly
from unit labels.

Thus for the **one-sided first-jet calculation** we can pass to the top
modulo Z and the next height modulo B. The third height is unchanged.
All the required X maps descend since X(V)Z is in B and X(V)B=0.
The return H from the third height is followed by projection, and
the return H from the second height descends by the preceding identity.
The square and the differentiated top and next-height identities pass
to these spaces. This is not a quotient by a proposed physical gauge
symmetry. In particular it does not require a compatible quotient
of the other-sign first jets.

The remaining top is the single V. If its first image shares G3 with
B, its support loses grade 3 and nothing else: 44 is not in V tensor V.
Both before and after deletion it must pass [the spinor
conditions](THREE-KERNELS.md). The only possible change is

    1234 -> 124   (decimal masks 30 -> 22).

In particular 023 or 0123 cannot share this 84, even though either
can use a different copy.

[Enumeration](coupled_overlap.rs) checks the two possible same-side
line incidences in each grade. When both maps occur their ranks
together are one if coincident, two if distinct. The two sides must
fit in the two available copies. [Results](coupled_overlap.log):
with mask 20 first, the support quadruples passing this screen drop
from 1344 to **490**. Including the equality/distinct flags, 1974
possibilities drop to 532; 224 of these have a shared 84 on this side.
[Independent product count](overlap_check.rs) instead sums allowed
rank pairs by grade and multiplies the counts. It recovers
[the same totals](overlap_check.log). These are finite incidence
patterns, not a count of actual maps. No claim is made on the branch
without mask 20, or on strict closure at the remaining patterns.
