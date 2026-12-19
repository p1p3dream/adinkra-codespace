# Exact bounded Weyl division for scalar descent

19 November 2026. Scope: the actual uncompressed post-hook \(X_5\) row on the fixed \(p^2D^{12}\) source family, with all declared scalar-preserving source gauges. This result does not implement physical target \(F\) or \(K\).

Use the charge-normalized chart \(\Phi\) with scalar row \(L=(D_a)_{a=0}^{31}\). The [source gauge image theorem](physical-fk-x5-fused-lowest-and-scalar-quotient-20261119.md) says that a polynomial row annihilates those gauge variations exactly when \(T=M L\) for a polynomial multiplier. For the row considered here,
\[
T_a=T_{2,a}+T_{3,a},\qquad
T_{2,a}\in p^2\Lambda^{13}S,\qquad T_{3,a}\in p^3\Lambda^{11}S ,
\]
since \(T\) is the actual derivative \(D_0\) applied to the homogeneous source row. A common overall sign does not affect the division test.

## There is no higher-band multiplier

Give \(p\) weight two and \(D\) weight one. The multiplier is unique and therefore homogeneous of weight 16. Write its Weyl decomposition as \(M=\sum_j M_j\), with \(M_j\) of momentum degree \(j\) and even exterior degree \(k_j=16-2j\). In the exterior-symbol chart,
\[
T_{j,a}=M_j\wedge e_a-C_a M_{j-1},
\qquad C_a=\sum_b B_{ab}(p)\,\iota_b .
\]
The minus sign is right Clifford multiplication on an even exterior form. The ordinary contractions satisfy
\[
\sum_a\iota_a(M_j\wedge e_a)=(32-k_j)M_j,\qquad
\sum_a\iota_a C_a=0.
\]
The second identity uses symmetry of the exact primal translation bracket and antisymmetry of the contractions. Consequently \(M_j=0\) wherever \(T_j=0\). In particular \(M_4=0\), so the zero \(p^4\) band forces \(C_a M_3=0\) for all \(a\). The actual bracket is generically nonsingular (rank 32 at \(p_0=p_1=1\) and all other coordinates zero, at all three pinned primes). Over the fraction field this makes every \(\iota_b M_3\) zero, so \(M_3=0\) as an exterior-degree-ten polynomial. This establishes that **a scalar factor must be pure \(p^2D^{12}\)**, without assuming away higher terms.

It follows that the only possible multiplier and the complete uncompressed checks at this row are:
\[
\widehat M=\frac1{20}\sum_a\iota_a T_{2,a},\qquad
T_{2,a}=\widehat M\wedge e_a,\qquad
T_{3,a}=-C_a\widehat M
\quad (0\le a<32).
\]
The test involves no large gauge-parameter basis and no sketch. At characteristic zero, simultaneous exact equality of these two bands is sufficient for scalar factorization of this row. At a good prime, a nonzero residual is already an obstruction at characteristic zero; vanishing at several primes is not a characteristic-zero identity.

Because \(D_0^2=0\) in the actual primal table, the required scalar factor of \(D_0 A\) also satisfies \(D_0\widehat M=0\). In symbols its wedge and contraction parts must vanish separately. This includes the necessary condition \(T_0=0\) in the charge-normalized free spinor slot. It is a cheap supplementary check, not a replacement for the full residual.

## Literal source replay

The [column-zero receipt](../results/fk_eq40_20261031/post-hook-physical-x5-full-joint-77-20261119/source-x5-scalar-weyl-division-column0-20261119.json) uses all 48,048 source terms and the pinned reciprocal source transcript. It directly translates the free spinor coordinate by the inverse charge chart, assembles the ungauged row \(D_0 A\) in full symmetric momentum and exterior coordinates, recovers the only possible scalar multiplier, and expands it again. There are 220,220 leading residual coefficients and 718,718 cubic residual coefficients at each prime. The cubic contracted trace happens to vanish for this column, so that weaker test alone would give the wrong impression. Planted exact factors and independent cubic and leading mutations pass the expected controls.

The rank tool can also lift a complete modular kernel at the three pinned primes to primitive Gaussian-integer candidates by bounded rational reconstruction. It normalizes the kernel before combining residues and rejects inconsistent pivots or cells outside the rational reconstruction bound. That lift is only preparation for this uncompressed check and for testing the actual physical equations.

## Strict source descent and a second necessary check

The same argument gives a different, stronger restriction if the frame map \(A\) itself is required to be strictly invariant on the source, rather than invariant modulo a target gauge. A pure \(p^2D^{12}\) row \(A\) that factors through \(L\) has multiplier of total weight 15. The contraction-trace identity still kills the contribution from the preceding band, and the wedge trace has a nonzero signed factor \(32-k\). Since \(A\) has only one band, its multiplier can only have type \(p^2D^{11}\). Its right contraction then gives a \(p^3D^{10}\) term that has to vanish. Generic invertibility of \(B\) makes that multiplier zero. Hence **no nonzero pure \(p^2D^{12}\) frame row descends strictly through the full scalar-preserving gauge image**. This does not exclude sending a source gauge variation to a nontrivial target gauge; the 77-column \(F A K\) problem allows precisely that possibility.

For the weaker curvature-row test, write \(w_f=e_f\wedge{}\) and \(C_f=\sum_bB_{fb}\iota_b\), and let \(A_a\) be in the normalized charge chart. The recoverable factor can also be formed directly as
\[
20\widehat M = A_f-w_f\sum_a\iota_a A_a .
\]
Since any valid factor also obeys \(w_f\widehat M=C_f\widehat M=0\), a necessary condition independent of the other 31 components is \(T_f^{(2)}=T_f^{(3)}=0\). This cheaper one-column check is useful as a selection gate but cannot certify a survivor.
