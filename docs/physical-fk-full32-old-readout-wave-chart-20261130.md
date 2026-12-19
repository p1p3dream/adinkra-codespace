# The one-sided wave chart admits an exact regular split to the old action

30 November 2026.

The [one-sided propagating control](physical-fk-full32-one-sided-wave-pair-20261130.md) has the correct local wave count and pairing but no opposite Lorentz transport. It can now also be equipped with a **regular projection and section to the actual ordinary old gauge quotient**, with the exact old kinetic as an orthogonal summand on the two independent normal charts. The readout maps the physical kernel isomorphically onto the actual old \(44+84\mid128\) solutions and intertwines the literal supersymmetry there. The first obstruction to this construction is still the genuinely Lorentz-equivariant opposite transport. The off-shell old arrows cannot be required to intertwine the projection, even on the fixed null fibre before imposing the Euler equations.

**Scope:** This is the strongest local comparison established for the one-sided model. It matches the full ordinary quadratic form and the physical supersymmetry on the two independent normal charts, not a Lorentz-equivariant 11D lift. The null residual excludes only a surjective strict intertwiner to the unchanged old off-shell arrows; it does not exclude auxiliary mixing.

## Conditional exclusion of the torsion readout

If \(P:M\to O\) is a regular gauge-descending map and \(O\) is the ordinary old gauge quotient near the nonzero null divisor, then \(O\) is centrally free by its constant gauge rank. Every central torsion class \(t\) in \(M\) satisfies \(P(t)=0\), since a nonzero power of the uniformizer kills it. After specialization \(P\) kills the entire torsion fibre. This excludes a regular old-field readout from a one-simple kernel supplied by field torsion, whether [buried](physical-fk-full32-buried-torsion-pair-20261130.md) or [unburied](physical-fk-full32-unburied-normal-split-20261130.md). It does not say that every representation-only labeling defined just on solutions must descend to this regular readout. The zero wave crossing is a separate obstruction for torsion.

## Normal splitting of the literal old action and of the wave chart

Use the opposite curves \(p_\pm(s)=\pm((1+s)e_0+e_1)\). The two normal coordinates share \(s=0\); \(p^2\) is a unit times \(s\) locally. Let \(O_\pm\) denote the \(175\mid320\) ordinary old quotient there. The [literal old kinetic receipt](physical-fk-full32-null-residue-and-boundary-control-20261129.md) gives null ranks \(47\mid192\) and a nondegenerate normal crossing of rank \(128\mid128\) between the two physical kernels. These are ranks on the quotient after using the actual old gauge.

For each parity, choose at the two signs a full basis whose last 128 columns are lifts of the old kernel at \(s=0\); choose complementary columns so that the paired unit block is invertible. A regular Gaussian elimination of the unit block \(A\) on each side gives
\[
 K_O(s)\ \sim\ \operatorname{diag}\bigl(A_O(s),\,s H_O(s)\bigr).
\]
Specifically, for original blocks \(\begin{psmallmatrix}A&B\\C&D\end{psmallmatrix}\), the residual is \(D-CA^{-1}B\). The off-diagonal blocks vanish on the physical frames at \(s=0\), so the elimination does not change those frames there. The residual is divisible by \(s\) as a coefficient identity, and its divided constant term is the actual normal crossing. Both displayed matrices \(A_O,H_O\) are units on the normal local ring. No inverse momentum is used to define a readout. The one-sided wave chart \(X_\pm\) has the same simple physical blocks and sufficiently many unit directions; write its analogous form as \(\operatorname{diag}(A_X,s H_X)\). The active pairing may be taken in a regular local unit frame.

## Match the solutions and the action exactly

Choose an active Clifford intertwiner \(U_+\) from the old physical plus kernel to the one-sided physical plus kernel at \(s=0\), of the physical parity. Both are the single graded active simple. It also intertwines the compact little-group action: two compact implementations of the same action on the active charge algebra differ on a simple by a scalar character, which is trivial on connected semisimple \(\operatorname{Spin}(9)\). The opposite intertwiner \(U_-\) may be fixed uniquely by
\[
 U_-^{\mathsf T}H_X(0)U_+=H_O(0).
\]
Indeed the differentiated Ward identity restricted to opposite kinetic kernels makes both normal crossings invariant under the physical charges: all terms with the undifferentiated kinetic vanish against the two kernels. Nondegeneracy then makes the opposite map determined by this equation a charge and compact intertwiner as well.

In the chosen local physical frames use \(U_+\) as the constant right section and take the left section block to be
\[
 i_-^{\mathsf T}(s)=H_O(s)U_+^{-1}H_X(s)^{-1}.
\]
This is regular, equals \(U_-^{\mathsf T}\) at the shell, and matches the entire simple block \(sH_O(s)\), not just its leading value. Put the unit block at each sign into paired unit coordinates. Embed its \(47\mid192\) old directions in that many coordinate slots, with left section given by \(A_O\) in those slots and zero on the remaining unit coordinates. The remaining unit slots are an orthogonal, nonsingular auxiliary complement. Undo the Gaussian frame changes. This gives actual regular local sections \(i_\pm:O_\pm\to X_\pm\) and regular projections \(P_\pm:X_\pm\to O_\pm\), satisfying
\[
 P_\pm i_\pm=I,\qquad i_-^{\mathsf T}K_{X,+}i_+=K_{O,+}
\]
and its formal opposite form. In the local split, stationary elimination of the auxiliary complement leaves exactly the old kinetic. The new chart has no gauge, so the readout is already defined on its actual field quotient. Each map \(P_\pm\) has rank \(128\mid128\) on the physical null kernel and identifies it with the old physical quotient, including its normal wave crossing and compact types. The construction concerns independent normal charts and makes no claim of a compact-equivariant extension of every off-shell coordinate or of a Lorentz-polynomial global split.

## Why the old arrows cannot intertwine on the entire null field quotient

The literal archive gives a new fixed-null check. On the ordinary fermion quotient take \(\psi_0=0\) at \(p=e_0+e_1\), and project a raw vector-spinor back using the literal spinor-gradient columns. The diagonal closure residual \(2(F_aB_a-\kappa_{aa}I)\) on the \(320\)-dimensional quotient has the following exact data:

| Charge | Half-translation | Rank of the old off-shell residual | Exact nonzero entry |
|---|---:|---:|---|
| \(0\) | \(2\) | \(145\) | \(-4\) at raw slot \(33,33\) |
| \(16\) | \(0\) | \(16\) | \(1/3\) at raw slots \(80,47\) |

Both residuals kill all 128 literal old fermion Euler classes. They do not vanish on general off-shell fields at that same null momentum. A surjective readout intertwining a strict charge with the literal old arrow on the entire null quotient would transfer the strict square to the old fields, contradicting these matrices. The regular \(P\) constructed above is an action split and an intertwiner **on solutions**, not a strict off-shell intertwiner. Couplings to the auxiliary complement cannot be omitted merely because the action is orthogonal in the local split.

The full opposite charge modules of the construction still have different socle and top dimensions. Thus the regular old readout and kinetic split do not repair the opposite Lorentz obstruction, and this local comparison is not a full off-shell formulation or a global old-field readout. The proof of local matching is the unit-block and simple-crossing construction above. The [exact receipt](../results/component_euler_action_signature_20261129/full32-old-readout-wave-chart-exact.json) and [checker](../scripts/fk/seal_component_full32_old_readout_wave_chart.py) bind the earlier normal wave and old crossing receipts, audit the new literal null closure ranks, and test a regular signed two-frame kinetic split in compact exact matrices.
