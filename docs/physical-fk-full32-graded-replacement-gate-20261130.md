# A graded Spin(9) selection rule for physical null kernels

30 November 2026.

The all-lines calculation for the double-cap module can be replaced by a stronger and inexpensive test. On the two actual null multiplicity modules, compare the socle at one sign with the **opposite Ward-dual top**, retaining both parity and the central sign of the compact little group. If these counts balance, an ordinary compact-trivial physical kernel cannot be buried, even for multiple physical simples or lines mixed across several gauge summands. The statement is a necessary pairing test and does not require local flatness or an assumed kinetic ansatz.

## Exact graded defect identity

Extract the active Clifford matrix factor, fixing the opposite active factors as Ward partners so the induced morphism on multiplicity modules is even. Let \(X_\pm\) be those modules for the two signs, \(J\) the radical augmentation ideal, and \(L_\pm\subset\operatorname{Soc}X_\pm\) the proposed radical-trivial graded physical kernels. For a paired Ward kinetic with exactly those kernels, the necessary isomorphism is
\[
 X_+/L_+\ \simeq\ (X_-/L_-)^{\mathrm{Ward}\,\vee}.
\]
This follows because the image annihilator is the opposite kernel. The opposite dual exchanges top and socle; the Ward signs do not change the compact types or parities of these spaces.

Define the replacements and the surviving physical top images by
\[
 R_\pm=\{x:Jx\subseteq L_\pm\}/\operatorname{Soc}X_\pm,\qquad
 I_\pm=(L_\pm+JX_\pm)/JX_\pm .
\]
There is an exact sequence
\[
 0\longrightarrow \operatorname{Soc}X_\pm/L_\pm
 \longrightarrow \operatorname{Soc}(X_\pm/L_\pm)
 \longrightarrow R_\pm\longrightarrow0,
\]
and \(\operatorname{Top}(X_\pm/L_\pm)=\operatorname{Top}X_\pm/I_\pm\). Hence a necessary identity of graded compact characters at either sign is
\[
 [\operatorname{Soc}X_\pm]-[(\operatorname{Top}X_\mp)^\vee]
     =[L_\pm]-[R_\pm]-[I_\mp^\vee].
\]
In particular \(I_\pm=0\) if the kernel is buried in \(JX_\pm\).

The map \([x]\mapsto (n\mapsto u_n x)\) embeds \(R_\pm\) into the parity reversal of \(\operatorname{Hom}(N,L_\pm)\), with \(N\) the authenticated irreducible compact \(16\)-spinor. Each \(u_n\) is odd; the nontrivial element of the compact center acts as \(-1\) on \(N\). Thus the replacement flips **both** the parity and the compact center sign relative to the corresponding physical label. For ordinary even compact-trivial lines buried at **both** signs (\(I_+=I_-=0\)), the only permissible defect at each sign is therefore \(+\mathbf1\) in even center-positive degree, and either \(0\) or \(-N\) in odd center-negative degree. All other labels must vanish. The opposite sign may pick a different allowed replacement, but must pass its own test.

## New consequences for balanced presentations

For buried kernels of \(a\) compact-trivial simples, the replacement is a sum of copies of \(N\), because \(\operatorname{Hom}(N,\mathbb C^a)\) is isotypic. If only total socle and opposite top dimensions agree, then the defect identity forces \(a=\dim R\), a multiple of \(16\). If their dimensions agree **in each parity**, write \(a_0,a_1\) for the even and odd kernel multiplicities. The required identities are \(a_0=16 b_1\) and \(a_1=16 b_0\), where \(b_j\) counts replacement spinors landing in the opposite parity to the kernel labels. Thus a kernel of only the ordinary parity is impossible, and a nonzero mixed-parity kernel needs at least \(32\) active simples in total. These are necessary conditions only.

If the original dimensions balance also by center sign, a center-pure buried kernel of either sign is impossible at **any** multiplicity: \(L\) and \(R\) have opposite center signs and cannot cancel. Equivalently, for a center-positive buried kernel the central trace of the defect must equal \(\dim L+\dim R\), even when the ungraded dimension defect is zero. For an ordinary physical kernel and fully balanced parity/center counts, the general identity allowing unburied components forces \(R_\pm=0\) and \(L_\pm\cong I_\mp^\vee\). Equal kernel dimensions at the two signs then force each \(L_\pm\) to inject into its own radical top. A partly buried component is not allowed either. The existing normal-factorization and residue tests still have to be applied to any proposed unburied mechanism.

## Controls and scope

The original double-cap module is paired before removing the line, so its complete defect is zero and the rule excludes an arbitrary compact-trivial buried kernel across those paired copies, not just the signed one-line trial. The [one-sided wave control](physical-fk-full32-one-sided-wave-pair-20261130.md) shows what the defect looks like when the comparison actually succeeds: its plus defect is \(+\mathbf1\) even and its minus defect is \(+\mathbf1\) even minus \(N\) odd, because only the regular opposite vacuum has a full spinor of replacements. The unequal full modules are still not Lorentz transports. The [buried torsion control](physical-fk-full32-buried-torsion-pair-20261130.md) realizes the defect \(+\mathbf1\) even with no replacements at either sign; its physical crossing still vanishes. A passing character test is not an action.

The [exact receipt](../results/component_euler_action_signature_20261129/full32-graded-replacement-gate-exact.json) and [checker](../scripts/fk/seal_component_full32_graded_replacement_gate.py) bind the earlier literal compact spinor and paired controls. A four-radical multi-line control computes eight odd replacements for two even buried lines mixed across three exterior copies. The all-module conclusion is the exact sequence and parity/center argument above. This does not exclude arbitrary unbalanced quotient modules, kernels with nontrivial radical action, or an alternative off-shell formulation.
