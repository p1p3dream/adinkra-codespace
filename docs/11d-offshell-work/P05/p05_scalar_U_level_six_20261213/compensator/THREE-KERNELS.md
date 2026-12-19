# A first-jet proof of the massive support obstruction

This shorter argument replaces the entire two-copy exterior calculation
in [TWO-ORBIT](TWO-ORBIT.md) after the character reduction. It also gives
a necessary inequality when extra transverse grades are present.

At the top height m let there be c copies of the transverse spinor V
of Spin(9), with multiplicity space C. Allow even other top types.
Write g_r for the multiplicity of G_r = exterior power r of the
nine-vector at height m-1. Assume the first-jet contraction identities
of [PARENT](../minimal_tower/edge641/PARENT.md) on both heights in both
directions (in particular m ≥ 6 in the stated metric problem). Then

    g_2 + g_3 + g_4 ≥ 4c.

The remaining pair of [TWO-ORBIT](TWO-ORBIT.md) has m=11, c=b>0,
g_2=g_3=g_4=b. This violates the inequality for every b.

## One line at a time

Use the lowering operator X and its first jet H on the vertex fibre.
On a nonzero line in C, X(v)z has projections vᵀ gamma_J z for ordered
Clifford products gamma_J of each present grade, in suitable coordinates
on the image copies. This uses V tensor V = sum of G_0 through G_4,
without repeats. Let K_r in C be the kernel of the associated grade map
on multiplicities. Presence means the line is not in K_r.

* At least three grades must occur: on the top H(q)X(q)=I for a unit q.
  Project back to the chosen line. The five profiles on three diagonal
  entries are (1,0,0), (1,0,1), (0,4,1), (0,4,7), (14,8,7).
  No two span (1,1,1), by the [ten determinants in two frames](../minimal_tower/edge641/channels.log).
* If 0 occurs, both 2 and 3 occur.
* If 4 is absent, 0 occurs.

We justify the last two statements independently of the number of
other top copies. For an output coordinate I of a present grade,
project onto that image copy. The symmetric part of
H(u)X(v)+X(u)H(v) at height m-1 equals (uᵀv)I. Thus the projection of
H(u)X(v) equals the identity term minus the actual X(u)H(v) row
plus an alternating bilinear row. Evaluate on X(v)z from our line.
The left side vanishes and the second term uses the full top identity
H(v)X(v)z=|v|²z, **before** any projection back to that line.

On a present input coordinate J the alternating row is proportional
to uᵀ gamma_I gamma_Jᵀ v when that matrix is skew and zero otherwise.
Indeed the even sign changes distinguish the symmetric-difference
mask up to complementation, which is the same Clifford line in odd
dimension. Signed rotations permuting axes transport the coefficient
at fixed |J| and |I intersection J|. This is the [conjugation
test](../minimal_tower/edge641/BRIDGE.md). Put w=gamma_Iᵀv, remove
the outer gamma_I, absorb the common sign in the unknowns, and
polarize w wᵀ. With M_J=gamma_Jᵀ gamma_I the necessary equation is

    sum d_(|J|,|I intersection J|) M_J A M_Jᵀ = tr(A) I - A

for symmetric A and skew M_J only.

For output grade 0 only grades 2 and 3 can contribute. On A=I and
a grade-one matrix their columns are (36,20) and (84,-28) versus
(15,-1). Neither suffices alone. If 4 and 0 are both missing,
all of 1,2,3 must occur. Take I={1,2}. On the identity the three
coefficients are (7,14,42), and on a grade-four axis disjoint from I
they are (-1,-2,-6), in intersection classes (1,0),(2,1),(3,1).
The first row plus seven times the second reads **0 = 8**.
So 4 cannot be missing together with 0.

## From lines to multiplicities

K2 and K3 both lie in K0 and have zero intersection: losing both would
leave at most grades 1 and 4. Also K4 intersects K0 trivially.
Consequently K2 + K3 + K4 is a **direct sum**, not just three pairwise
disjoint planes. Its dimension is at most c, so the three grade maps
have total rank at least 2c. Apply the proof to transposed raising
operators on the indexed dual. Their first images annihilate the first
images of X since YX kills the top. Thus the two sides need 4c slots.

[Mask computation](support_jet.rs) uses commutation parities and
separating rows on all 31 nonempty supports ([log](support_jet.log)).
[Literal control](support_literal.rs) uses signed matrix multiplication
on the three decisive row tests, and checks the all-grade positive
identity on 680 axes ([log](support_literal.log)). Neither control
assumes the existence of a kinetic pairing.
