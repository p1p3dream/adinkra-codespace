# Degree-14 vector parent: integral adapter gate

Date: 2026-10-31. This records exact inputs and the remaining image calculation, not a completed irreducibility result.

## Bound physical operator

The normalized 935 intertwiner supplies the exterior-eight symbol of

\[
L_{14}(v)=\operatorname{Weyl}\bigl(\iota_{935}(\operatorname{STF}(vp^3))\bigr).
\]

All 44 Chevalley polarization coefficients through cubic momentum order are exported. The independent [coefficient audit](degree14-vector-null-polarization-export-audit-20261031.md) checks the source action, harmonic trace, normalization, and path transport. The exact [frame receipt](../results/direct_splitting_grade14_frame_join_20261031/receipt.json), SHA-256 `c7ed51f46e0abed88ce536a21259881e36e5bd31fa2a9b8526e85c351ea62d26`, joins all eleven vector labels and ten simple-root gamma commutators. It gives (x_0=v_1, x_1=-w_1), hence (s=p^2=-t) on the exported Chevalley curve. The [physical series](../results/direct_splitting_grade14_physical_series_20261031/receipt.json) applies that parameter change and the complete signed vector permutation.

The exact [Weyl-to-PBW reduction](../results/direct_splitting_grade14_weyl_20261031/receipt.json), SHA-256 `bd202702127f1e69d297eb83c9ce932003e60925fd185b7a3c1f8bbd6aa78b07`, has 470,348 sparse records, common denominator 130, and powers through (s^7). It reconstructs every exterior-eight principal symbol. An [independent audit](degree14-vector-weyl-reduction-audit-20261031.md) checks all 2,048 gamma pairings, W2 through W5 controls, all binary records, and all 44 principal symbols. A further [full null Fock cross-check](../results/direct_splitting_grade14_weyl_20261031/semisimple-crosscheck.json) matches all 65,536 matrix entries of the normalized highest polarization against direct exterior quantization. These are operator checks, not constrained-image results.

## Integral image order

For each vector basis element let (ell_i) be its left Clifford operator. The regular-source map (L:igoplus_i U_{\mathcal O}\to U_{\mathcal O}) sends ((u_i)) to (sum_iell_i u_i). The actual vector source is the full preimage

\[
C'_L=\ker(M_\sigma L)\cap\ker(N_{\rm old}L),
\qquad I'_\sigma=\widehat F_{120}L(C'_L).
\]

The old comparison object is (I_\sigma=\widehat F_{120}(C_\sigma)). Form each image as an integral lattice before taking its intrinsic fiber (I/sI). Pointwise reduction of the operators at (s=0) is not equivalent. The exact rational [DVR lattice core](../scripts/offshell11/dvr_jet_lattice.py) keeps pivot valuations; its [saved scalar-14 replay](../results/direct_splitting_grade14_scalar_fhat_dvr_20261031/receipt.json), SHA-256 `0805e6d979b4101ceb131ef240b0db2b279d759427b419a67cde3902d80478da`, recovers one intrinsic generator of valuation three even though the pointwise image has rank zero. This validates the core against the old operator, not the new image.

After active-Q Morita reduction to K=S_D tensor S_rad tensor S_rad*, the scalar and incoming odd-16 low types are submodules of K. For these types the prior exact theorem makes (M_\sigma,N_{\rm old}) vanish on the complete corresponding Spin(9) isotypic submodules of K. Their first image comparison can therefore bypass full constraint matrices and use isotypic projections of (\widehat F_{120}L). The [scalar unit reduction](degree14-vector-parent-scalar-unit-reduction-20261031.md) further excludes both longitudinal polarizations in K. Its remaining gate is the complete transverse (9\otimes U_9\to1) contraction. A nonzero contraction can retain the original scalar; the incoming odd-16 lattice and full physical head remain separate tests. No bounded valuation theorem for the new whole image is yet proved.
