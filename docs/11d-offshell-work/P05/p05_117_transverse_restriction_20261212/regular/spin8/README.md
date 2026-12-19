# The transverse 117 carrier is minimal for the wave with Spin(8)

**On the pinned normal trait, every proper saturated matched subpair of the transverse word span V stable under the 32 charges and this transverse Spin(8) has invertible equation.** The whole pair carries the nonzero-null 256. This is wave minimality, not ordinary irreducibility: proper subpairs do exist. This tests all such subpairs, rather than only the 36 complementary examples in the [GL4 screen](../low/README.md).

## Classification of the possible subpairs

Use the [actual single117 transverse restriction](../../README.md), not the whole generic 117 module. Work over its characteristic-zero normal DVR R with parameter δ and field K. The Spin(8) fixes the ninth transverse axis; its four isotropic pairs are gamma labels (a,a+5) for a=2,3,4,5. It contains the GL4 algebra of the signed bank. As in the parent proof, subtracting the spin implementer on the charge factor does not change subspace stability: every charge-stable space is already stable under this implementer over the generic field.

After extending to the split count frame t²=δ, remove the active Clifford factor. The reference span is the full radical Clifford simple tensored with the matched multiplicity N. The odd-count part is X tensor N, where X is the even-mask chirality and the invariant equation seed v identifies N with X*. Both are the transverse Spin(9) gamma-traceless vector-spinor 128. The restriction to Spin(8) is multiplicity free: the nine-vector becomes 1+8v and the spinor becomes 8s+8c; subtract the spinor trace from their tensor product. The result is 8v tensor (8s+8c), giving 8s, 8c, 56s, 56c once each. Equivalently interlacing the doubled B4 weight (3,1,1,1) gives (3 or 1,1,1,±1).

Generic charge submodules have the whole Clifford factor times a multiplicity subspace N'. If Spin(8)-stable this must be a sum of a subset of the four distinct types, even over a splitting extension. In the T_t count frame the corrected transverse action is constant, so N' is constant there. In particular no t-dependent family mixing isomorphic copies is missed. Any such generic submodule has unique saturated matched intersections with the field and equation lattices. Conversely the field and equation spaces of a generically matched subpair correspond under D_K. We exclude a wave even after extension, which suffices before extension. Proper subpairs exist over K, for example the sum of the two 8 types separated from the 56 types by the transverse Spin(8) Casimir.

## The necessary invariant test

For a subpair the cokernel injects into the parent cokernel W, the ordinary active 256. This follows by taking the unique generic preimage of each integral boundary, as in the [low-count argument](../low/README.md). A nonzero image gives a nonzero ordinary scalar in the active Morita corner. For an integral equation lift T_t sum_n t^n z_n, the read sees only pr_5 z_{-5}. Integrality forces pr_3 z_{-5}=0. The odd part and projection to Spin(8) invariants preserve N', the low constraint, and the scalar read. This uses only the corrected action, the ordinary identification of W, and the [archived count filtration](../../../p05_117_gauge_complex_diagnostic_20261210/original/witness-tests/clifford/PROOF.md).

Consequently there must be a nonzero A in End(X) such that (A tensor 1)v lies in X tensor N', A commutes with Spin(8), and this vector has zero count-three projection. It is enough to check three literal count-three coordinates **after** imposing the commutant. No count-five ordered-product constraints are imposed.

## Certificate

Use the 22 signed integer matrices B_i in the [GL4 bank](../../../p05_117_gauge_complex_diagnostic_20261210/original/witness-tests/clifford/CLIFFORD-CLOSURE.md). A Spin(8) invariant is in this bank. The Lie operator J for M=Γ2 Γ3 in the bank convention is

    J = sum_i h_i Q(M e_i) Q(e_{15-i}),    [J,Q_i] = 4 Q(M e_i).

The spin commutator is checked literally on 256 masks and 16 labels. The GL4 root Γ2 Γ8 commutes with every B_i as a control. Imposing [J,A]=0 gives 18 independent rows; Γ7 Γ8 adds none at either prime. For count three use stored raw keys (0,31,65311), (0,31,65390), (0,31,65438) in (r,u,m) order. The combined rank is at least 21 by nonzero pivots at 65521 and 65537; test.log records the actual row choices. The [independent certificate](AUDIT.md) uses a different group element and three different rows.

There is an exact upper bound: I commutes and (I tensor 1)v=v starts at count five. Thus the kernel over characteristic zero is precisely the scalar line. Since v is a perfect tensor, a nonzero multiple has full multiplicity support, forcing N'=N. This contradicts properness. The 14 proper nonempty geometric subsets all fail to carry the wave. No claim of minimality for arbitrary charge-only or GL4-stable subsets, or for other copies in the full 117, follows.

This is neither strict off-shell closure nor a global action. The matched defect 329273 and ordinary origin dimension 583 are not wave counts.
