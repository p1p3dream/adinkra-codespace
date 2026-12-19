# P05: a scalar-to-three-form parent changes the gauge, but not the forward obstruction

The earlier first-order graph obstruction assumes the old gauge resolution. The test here changes that premise directly: replace two gauge-free old internal scalars by external three-form gauge potentials using the standard [first-order form-duality parent](https://arxiv.org/pdf/hep-th/0306023v3#page=2), Eq. (1.1). No frozen dilatino/gaugino rows enter this construction. This parent passes the kinetic, gauge and on-wave arrow checks at zero tilt but fails the off-shell forward embedding.

## Independent parent and actual gauges

Work on the five-dimensional external slice \(p_7=0\). Use the two original scalar readouts \(\sigma_+=(i/2)C_{5,9,10}\), \(\sigma_-=(i/2)C_{5,6,9}\) and their unit weight representatives. They annihilate the actual old input gauges. On this slice, both the old scalar Euler columns and the corresponding readout rows factor through \(p^2\); all 15 quadratic coefficients are checked in each direction. The other old fields and their equations are retained.

For each scalar introduce a three-form \(U\) and an independent one-form \(J\). With mostly-plus metric and lower volume \(+1\), set \(T(p)U=-*(p\wedge U)\). The parent is
\[
 S[J,U]=\tfrac12\langle J,J\rangle-\langle J,TU\rangle .
\]
The nonzero scalar normalizations can be put in the overall pairings. The \(J\) equation is \(J=TU\), with a constant invertible rank-five Hessian per copy. The \(U\) equation is \(dJ=0\); the checker verifies the formal-adjoint symbol by the volume pairing with \(p\wedge J\). Solving this branch locally as \(J=d\sigma\) recovers the scalar action, while eliminating \(J\) gives the dual action. The result does not require assigning a propagating kinetic to any new fermion.

The new gauge and its two reducibility stages are
\[
 \delta U=d\Lambda_2,\qquad \Lambda_2\sim\Lambda_2+d\Lambda_1,\qquad
 \Lambda_1\sim\Lambda_1+d\Lambda_0 .
\]
All adjacent symbol compositions vanish identically. At nonzero momentum the ranks from degree zero through the three-form gauge are \(1,4,6\). For each copy the dual Euler symbol \(T^\dagger T\) has rank four at pure time and rank three at nonzero null. Modulo the rank-six gauge, this gives zero and one Euler waves, respectively. At null the matching \(p\wedge U=(*p)\sigma\) gives a bijection on the scalar and three-form wave quotients, with a nonzero curvature. This is a statement at nonzero momentum, not an identification of constant scalar modes or a local potential-to-potential inverse.

## Local transformed arrows

In the literal old boson-to-fermion map for each charge, replace \(p_a\sigma\) by \(J_a=(T(p)U)_a\). This is polynomial, and the new input gauge is annihilated because of the exterior composition. On waves \(J=p\sigma\), recovering the old map.

Let \(r_i\) be the old \(i\)-th fermion-to-scalar arrow for either scalar. Its literal row depends only on vector-spinor slots \(5,6,9,10\); an external old gradient gauge has no component there. Let \(V=\Gamma_0\cdots\Gamma_4\) with lower gammas and act slotwise on the old spinors. Define the new, constant fermion-to-three-form arrow by
\[
 (\delta_i U)_{abc}=r_i\big(V^{-1}\Gamma_{abc}\psi\big).
\]
The checker verifies every coefficient of \(p\wedge\Gamma_{(3)}=(*p)V-\Gamma_{(4)}\not p\). On old fermion waves \(\not p\) kills the internal spinor slots used by \(r_i\). Thus \(p\wedge\delta_i U=(*p)\delta_i\sigma\), without division by momentum. This is a local arrow for the new potential, not a local inverse for Hodge duality.

At \(p=(1,1,0,0,0)\) and the rotated holdout \((5,3,4,0,0)\), the literal old Euler and gauge arrays give \(32|32\) old wave classes. Replacing the two scalar lines preserves that count. At each covector all eight forward and reverse wave identities for each of the two scalar channels pass. The remaining arrow components are unchanged. These are on-wave compatibilities, not strict bracket closure.

## Pure-time failure of this changed section

Two ordinary scalar directions become eight spatial three-form quotient directions. Before Euler equations the new pure-time quotient is \(50|80\), not \(44|80\). The prescribed dualized forward arrows still generate all 80 old odd directions. Over \(\mathbf Q(i)\), the two exact simple-map spaces have dimensions \(2,0\); evaluating their bases gives **16/80 odd and 10/50 even**. Both injectivity tests fail.

Thus this is a genuine changed gauge resolution with a nonsingular algebraic parent variable and no extra waves, but it does not yield a boson-only strict completion with the displayed arrows. Neither the individually matched wave arrows nor replacing the two scalar potentials is sufficient. A different fermionic gauge/auxiliary sector, a different choice of arrows, or a broader resolution would require its own test. No finite-tilt or full 11D assertion follows.

[Checker](../../../scripts/offshell11/p05_doublet_dual_scalar_parent.py) and [receipt](p05_doublet_dual_scalar_parent-20261202.json). Receipt SHA-256: 5de0be20e602880fbd67aa90536f6aaa47d4fca39268721687512a1d10701cbb (byte-identical local replay).
