# Simultaneous relative Lorentz test passes on all 78 slots

**Result.** All 144 corrected mixed charge/rotation pairs and all 36 independent rotation pairs agree with the actual corrected operator algebra on the relative cokernel
\[
 (R/\delta^2)^{10}\oplus(R/\delta)^{68}.
\]
Every residual coefficient below the **target** row's differential power vanishes. Exact row division supplies relative homotopies for both field and parameter residuals. This does not yet verify the simultaneous ambient homotopies or a Lorentz action on the pullback.

## Relative maps and normal factors

The field maps use physical input labels. With \(v_b\) the vector, \(s\) the scalar, and \(w_{bc}=-w_{cb}\) the normalized antisymmetric field, they read
\[
 N'_av_b=g_{ab}s/9+w_{ab},\qquad
 N'_as=1152\delta v_a,\qquad
 N'_aw_{bc}=-64\delta(g_{ab}v_c-g_{ac}v_b).
\]
The raw-trace factor one therefore contributes \(1/9\) in metric components. The old spinor returns to the scalar-family spinor by the literal normalized \(C_a\); the latter has zero relative return. For the other length-one projections, use the sealed null parameter primitives and regular division: \(d t=\delta e\), \(dZ=\delta Y\), and \(Z(0)=d_0b_0\) give \(q=(Z-db_0)/\delta\) with \(dq=Y\). No individual normal solve was replayed. All parameter matrices are fixed from the field matrices and the diagonal differential, with the odd sign for relative charges.

## Actual corrected reference bracket

In the transported convention, \(N'_a\) contains only right Clifford factors and lambda transport. It commutes with all left radicals, including the normal correction, so the mixed reference is zero.

For rotation pairs let \(A_a=\tfrac12 T_{a,\mu i}h^{ik}S_kR_\mu\) be the removed active-times-radical term. The corrected operators commute with these terms, and hence
\[
 [N'_a,N'_b]=[N_a,N_b]-[A_a,A_b].
\]
The geometric compact term is calculated from the literal transported spin matrices, with the sign from the lambda vector fields and the transpose from the physical input labels. The checker verifies its action against the charge maps on every slot. In the removed bracket, the scalar contributions cancel. The left-active commutator term has exactly the active spin action of the geometric compact term, checked on all 36 pairs. The remaining radical-quadratic term is evaluated with the literal relative charges and subtracted from the compact multiplicity action. It is not discarded at the nonzero normal coordinate. Neither commuting corrected rotations nor the uncorrected raw compact bracket was substituted for this reference.

## Exact homotopies

After subtraction, the receipt lists 1,504 mixed and 484 rotation residual coefficients divisible by their target-row powers. It records the actual quotients as sparse maps from fields to parameters. The checker verifies the resulting differential identities on both slots, including the opposite parameter sign for the odd mixed residual. No ambient compatibility, genuine Lorentz pullback lifts, kinetic pairing or spectrum statement follows from this lower-cost relative pass.

[Exact receipt](p05_full32_cartan_simultaneous_relative_lorentz-20261203.json) and [checker](../../../scripts/offshell11/p05_full32_cartan_simultaneous_relative_lorentz.py).
