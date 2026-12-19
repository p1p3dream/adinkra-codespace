# The ambient mixed commutator passes on the vector input

**Result.** Both mixed pair types, 16 and 128, pass on the remaining length-two vector field and parameter. This extends the scalar-input audit, not the rotation-pair audit.

The fixed-homotopy test uses the [scalar-block sign convention](p05_full32_cartan_ambient_mixed_scalar_input-20261203.md):
\[
 T=N'H+RG+Gq-H\ell,\qquad O=fK+T,\qquad dO=Od.
\]
The saved relative mixed \(K\) vanishes on vector inputs. The exact computation retains the three Lorentz intermediate channels (raw trace, 44 and 36), the old spinor intermediate from \(q\), and the charge primitive on the new 36 in \(H\ell\). All are reconstructed from the saved single-map coefficients in their pinned spectator conventions.

For the vector parameter the raw coefficients of \(O_s\) have supports 1,216, 99,076 and 1,740,032. At order zero the genuine count-zero ghost-zero primitive has 2,432 entries. The first-normal residual \(O_{s,1}-Dg_0\) has 99,080 entries and its ghost-zero primitive has 158,528. On each order the opposite active Clifford labels determine the candidate uniquely, and all 32 active and radical lambda coefficients are then verified. There is no earlier leading primitive freedom in this low-ghost solve.

Set \(J_s=g_0+\delta g_1\). The regular \(J_e=(O_s-dJ_s)/\delta^2\) has 1,748,292 entries. The checker verifies its parameter identity on the actual coefficients. The field identity \(dJ_e=O_e\) follows by coefficient cancellation from \(dO=Od\) in the torsion-free cochain module. No field equation is used.

On this input the projected first pullback correction \(\pi(-\widetilde T+d_A\widetilde J+\widetilde Jd_L)\) equals \(fK\). Thus the corresponding commutator on arbitrary pullback fields with vector relative input is a genuine gauge variation, not just zero in the relative cokernel. The three length-one inputs and the rotation pairs are separate.

[Exact receipt](p05_full32_cartan_ambient_mixed_vector_input-20261203.json) and [checker](../../../scripts/offshell11/p05_full32_cartan_ambient_mixed_vector_input.py).
