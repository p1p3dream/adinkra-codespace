# Three-height transfers on the seven-package remainder

Under the [strict free deletion contract](FREE-DELETION.md) continue
[SEVEN-HEAD](SEVEN-HEAD.md) from 157 to **138 undecided supports**.
Only the archived rank cones and the tests below enter the new count.
All arithmetic in the readers is checked Rust 2021. The independent
all-pairs worker and any partial output from it are not premises.

## The entire 45,44,28,27,19,18 prefix (16 supports)

Put t=x45=x44, z=x28, y=x19, e=x18-y. The cone rays give t>=y,
e>=0. Take SL(3) x Spin(5) at the maximal three-height 22 as in
[SEVEN-SUPPORT](SEVEN-SUPPORT.md). The top is

    Sym² A x V^t  +  Alt² A x (V^y + 1^e).

Here A is the three, V the five-vector, S the spinor four. The
[local columns](ten_corner_transfer.log) are in t,z,x27,y,e order,
with changes at the end for the seventh package. They include all
dominant labels with three-height >=21, four-height >=24 or
five-height >=26. These are exactly the Levi rows at the required
heights: all off-Levi negative roots lower by at least two.
[Second reader](ten_corner_check.rs) checks the complete symbolic
table against each actual cone ray and tests the three exceptions.
The first reader conservatively leaves all three open; use the
[second ledger](ten_corner_check.log) for disposition.

For 13 packages the extra column is zero in all these rows. The
[corner proof](six-local/mixed19/DECISION.md) gives y=t. It uses
the symmetric-cube slots and the four-face, not the number of lower
packages. On this exposed face e=0 by the ray check. All hypotheses
of the local three-, four- and five-face contradiction of SEVEN-SUPPORT
now hold. No assumption that a six-package exclusion persists under
general additions is being made.

* Extra 9 adds just 77711 and 66644. Neither is a symmetric cube
  slot or on the four-face. The -62208 determinant concerns the
  universal length-five source, not the support: the head is still
  a quotient of the same symmetric spinor cube. So y=t as before.
  But x9 <= t-y on every ray (the three rays with equality y=t
  have x9=0), impossible on the support. No five-face transfer needed.
* Extra 10: compress the transverse derivative of [THREE-FACE](THREE-FACE.md)
  to the alternating cube times S, label 77711. Only the alternating
  top contributes, once per scalar and vector copy. The input count is
  y+e=x18 and the available count is x18-x10. On the scalar the
  compression is gamma_i; on the vector use the embedding
  s -> (gamma_j s)_j and contraction divided by five. This gives
  sum_j gamma_j gamma_i gamma_j / 5 = -3 gamma_i / 5.
  Thus the derivative block is invertible. But Y'X + YX' has
  rank at most rank X + rank Y on this block, at most the available
  dimension by YX=0. Cancel the common factor four. This forces
  x10<=0, not allowed.
* Extra 17 adds no local column, but e need not vanish at y=t.
  Only **scalar source copies** were added to the alternating top.
  The hook-16 capacity remains 2t and its two vector sources are
  unchanged. Its dual injection proof on pure and mixed lines in
  SEVEN-SUPPORT uses those lines alone. The whole alternating cube
  is still tight: capacities t+e for S and t for 16 match
  S x (V^t + 1^e). On that cube the transverse derivative identifies
  gamma_i ker X with im Y for each i by tightness. Products of
  two gammas thus preserve ker X, so it is S x W by the full even
  Clifford action on the letter. **Diagonal Spin(5) stability**
  makes W a submodule, hence W = W0 + V x D1 by Schur. If D1
  were nonzero the same missing-vector line would contradict the
  alternating hook equations (mask 001010 of SEVEN-SUPPORT).
  Thus the 77731 arrow is still invertible, regardless of W0.
  The four- and five-faces are unchanged: neither e nor x17 acts
  there. The ordered three-arrow contradiction applies verbatim.

## The next three lists

The [general screen](ten_tilt.rs) proposed three certificates.
Only height (1,1,1,0,0) is used. [Direct columns](ten_prism.log)
give maximal height 23, with only 97711 and 97731 possible.
Write p for the latter. At height 22 the 88620 and 88640
capacities u,v must satisfy u+v>=2p.

Indeed both receive the 97731 spectator with transverse type
T=31, the gamma-traceless vector-spinor. The SL(3) projection
is the same (add the weight -++). The Spin(5) channels are V
and symmetric traceless H. Inside Hom(S,T) the two maps are

    v -> (v_j I - gamma_j gamma(v)/5)_j,
    H -> (sum_k H_jk gamma_k)_j.

Both are gamma-traceless. Pair the first after multiplication
on the right by gamma(q) with the second. The gamma-trace
term vanishes, leaving 4 H(v,q), nonzero as a tensor.
Thus the off-diagonal derivative has rank at least p on copies,
also in reverse. Other spectators cannot cancel a restriction
to these copies. The two rank bounds sum to 2p, while each
capacity bounds the associated X and Y ranks together by YX=0.

[Independent substitution](ten_prism_check.log) on 34+14+14 rays:
for 30,29,28,27,20,16 with last 13 or 15, u+v-2p <= -x16.
For 77,45,44,30,29,20,9 it is <= u1-x45, where u1 counts the
first-height vector at 14. The checker verifies the pure spinor
signature at 15, so u1=0 by [the long-spinor inequality](SEVEN-SPARE.md).
All three contradict positivity. No other tilted cut is used.

These are obstructions to a free module being discarded by a strict
surjection. They decide neither general gauge presentations nor the
full off-shell question. The 256 nonzero-null states, ordinary 583
at the origin and 329273 matched defect are distinct and unchanged.
