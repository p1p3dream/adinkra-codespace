# P04 old-law variation: a repaired hook block, not auxiliary closure

The frozen ten-copy (A) admits the [bounded W1408 hook obstruction](direct-splitting-p04-1408-strict-gamma2-aa-obstruction-20261031.md). A different, exact old-old solution can repair that hook block, but the displayed continuation requires **13 auxiliary copies of total dimension 6,182**, not a change of coefficients on the old ten-copy carrier. This branch is paused after a second sequential A-A holdout.

## Exact positive gates

At (p=e_0), the complete pure-hook source-to-hook quotient test has an exact relation with old hook-return coefficients

\[
(-17/9720,-1/540,0,0),
\]

the strict source-descending (W_{1408}) path (M) at coefficient (1/3), and translation coefficient (1). All 605 projected pure-hook source columns and 8,786 quotient rows were scanned. This is one complete fixed-pair hook **block**, not full (A\to A) closure. The 37 old-old multiplicity equations plus nine selected unsymmetrized gauge equations admit those four hook coefficients in an exact 114-column solution.

The concrete solution passes the complete (p=e_0) old-fermion gauge cycle: all 32,768 ordered charge/gauge-spinor triples and all 10,485,760 transverse cells vanish exactly. There are 27,392 nonzero longitudinal cells. Its coefficient denominator is 169,361,280; the largest observed numerator is 34,521,822,720, well inside signed 64-bit range. The sparse evaluator was calibrated against nine exact outputs of the earlier six-irrep evaluator. An independent audit rebuilt the old-old and selected gauge equations and 927 holdout rows; it **did not** independently replay every full-e0 cell.

Given homogeneous Lorentz-equivariant polynomial (X), (Y), and (K_\psi) of degrees (0,1,1), the nonnull reference result implies the polynomial identity (p_uM_v-p_vM_u=0) for (M=YXK_\psi). The nonnull orbit is Zariski dense, so the identity includes null (p). An explicit local gauge parameter is

\[
L(p)=\frac1{12}\sum_{u=0}^{10}\frac{\partial M_u(p)}{\partial p_u},
\qquad M_v(p)=p_vL(p).
\]

This is Euler's identity for the quadratic (M), not division by (p^2). Its premise uses the typed Lorentz covariance of the active form and hook maps, including their metric duals; the reference-cell computation alone would not justify the global statement.

The canonical source Clebsch rows of grades 0 through 4 give 562 mutually orthogonal (C\Gamma^{(k)}) matrices. All 562 were checked directly on 32 spinor inputs; no active source copy has grade five. Thus (\operatorname{rank}K_A(e_0)=562), and the displayed minimal quotient has dimension (6182-562=5620). Through the fixed old 320-dimensional fermion quotient, the (A\to A) rank deficit is at least **5,300** without more fermions or a changed gauge/constraint category. This is a size preflight, not an off-shell dimension theorem by itself.

## Sequential failures and stop rule

The first concrete 13-copy fit gives the ungauged spatial form11-X0 diagonal (6517/972), not the hook-normalized translation (1). A second 51-equation affine fit imposes that diagonal exactly and again passes all 10,485,760 full-e0 transverse gauge cells. Its next ungauged block, form55-X0 on every 45 spatial two-form basis vector, has diagonal (-10283/648), leaving residual (-10931/648) against translation. The chosen (W_{1408}) return lands only in hook429, so it cannot alter either form diagonal. These are rejections of two **particular** fits, not a no-go for the entire old-old affine family.

The increasing auxiliary size, 5,300-rank gap, and sequential A-A failures make further arbitrary 114-coefficient tweaks a poor next use of computation. The next bounded test should return to the original ten-copy (A) and add a genuinely different fermion return channel.

## Receipts

- Hook quotient relation: `new_fermion1408_free_old_hook_aa.json`, SHA-256 `f9d6e0b602a8fe8952b93f38f72ce7faf7f23e4323fed2c8302f0c9a8f571495`.
- First concrete fit: `new_fermion1408_old_affine_concrete.json`, SHA-256 `da521d323dcd4c0abd0290f60b1f30c6f727e7b7331eb3b003db24b4f987c863`.
- First full-e0 gauge cycle: `new_fermion1408_old_affine_full_e0.json`, SHA-256 `f5610fc1b691f5ce606c5e15994d3f0a57f3fe7af835551f8418d79d230d28ff`.
- Independent bounded first-fit audit: `new_fermion1408_old_affine_independent_audit.json`, SHA-256 `151b71992886b84614b6266bf5b359e3d5c0b5c44443e2bb30c87f2b867ef98c`.
- (K_A) rank and size: `new_fermion1408_old_affine_ka_rank.json`, SHA-256 `b9ba15c8fb11615a3e6b695f1ebe50351505846034cce6e6745675e97f2ee42c` (independent audit pending).
- First form11 holdout: `new_fermion1408_old_affine_form11_aa.json`, SHA-256 `63702f20726a01ef093f29dadfea8696a11e3a3b588783ef31e848ba40ebed45`.
- Second fit and full-e0 gauge cycle: `new_fermion1408_old_affine_two_block.json`, SHA-256 `fb0831e45dc276316379e59379aedf8a64476e39dcc4551001da0c3517517fc4`, and `new_fermion1408_old_affine_two_block_full_e0.json`, SHA-256 `17feec208900825bad9ff877a179e5c3344dbb60f387de733a992f7ac431a179` (independent full-cell replay pending).
- Second form55 holdout: `new_fermion1408_old_affine_two_block_form55_holdout.json`, SHA-256 `5ae3563df5c09529e43f36c503452c9ee4a176e468b81b57e0cfe4b6111175a4` (independent audit pending).

All filenames in this list are relative to `results/direct_splitting_p04_aux_mixed_h3_20261031/`.
