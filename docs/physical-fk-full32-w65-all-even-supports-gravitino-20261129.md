# The W65 gravitino cross gate with all even Fock supports

29 November 2026.

The remaining positive metric Fock supports have exact reduced couplings to the old gamma-traceless gravitino. Together with the [outer](physical-fk-full32-w65-reduced-gravitino-family-20261129.md) and [inner](physical-fk-full32-w65-inner-threeform-gravitino-20261129.md) three-form calculations, these give a criterion on the full W65 timelike even embedding family: the old arrows and signed Gram are compatible **if and only if the two reduced source columns are independent**. Dependent columns do occur, but their forced norm ratio disagrees with the old arrow. For every compatible choice the mixed collective leakage has real inertia \((288,288,0)\).

## The remaining metric couplings

The degree \(4,8\) metric highest vectors and degree \(5,3,9\) odd highest vectors were projected with the compact pairing after solving all five simple-root equations and imposing the trace constraint. The sparse systems have \(254,1381,645,111,1466\) columns and rank one less than their column count. These are actual projected highest-line pairings, not individual components of the right weight.

| Transition | Source squared norm | Target squared norm | Highest overlap | Unit-source squared coefficient |
|---|---:|---:|---:|---:|
| Metric degree 4 creation to 5 | \(385/9\) | \(77/2\) | \(385/12\) | \(15/8\) |
| Metric degree 4 contraction to 3 | \(385/9\) | \(70/3\) | \(-385/18\) | \(11/8\) |
| Metric degree 8 creation to 9 | \(440\) | \(8085/16\) | \(-385\) | \(4\) |

The old metric product test has projection squared norm \(2/6=1/3\) to the unit source channel. On the real \(4/12\) pair the \(1/\sqrt2\) factor cancels the unit polarized charge's \(\sqrt2\). Degree 8 is a single real copy: the metric type is real, the compact Fock real structure preserves degree 8 and squares to one there, and a unit norm intertwiner can be chosen real. There is no pair-splitting factor, so the normalized squared coefficient includes a factor \(2\) from the charge in this case. In the chosen output chirality the degree-4 contraction entry supplies the conjugate degree-12 creation entry at output degree 13. The orthogonal vacuum pair coefficient is still \(1\).

## Rank two is the complete compatibility condition

Take the metric mode coefficients \(a,b\in\mathbb C,\ c\in\mathbb R\) at \(0/16,4/12,8\) and the positive three-form coefficients \(\alpha,\beta\in\mathbb C\) at \(2/14,6/10\), normalized with
\[
 |a|^2+|b|^2+c^2=|\alpha|^2+|\beta|^2=1 .
\]
Signs and phases of partners in each pair follow from the fixed Fock real structure. The \(1_-\) trace embedding and its negative three-form component still come from the actual old trace arrow. Neither new even choice introduces an additional old trace channel in \(54_+\). In output degree order \(1,5,9,13\) the squared magnitudes of the two columns are
\[
 |T_M|_{\rm rows}^2=(|a|^2,\tfrac{15}{8}|b|^2,4c^2,\tfrac{11}{8}|b|^2),\quad
 |T_A|_{\rm rows}^2=(\tfrac73|\alpha|^2,\tfrac{14}{3}|\beta|^2,5|\beta|^2,\tfrac{10}{3}|\alpha|^2).
\]
These formulae use unit old source channels. Each row coefficient is a fixed nonzero phase and magnitude times that mode coefficient or its conjugate. The three-form branch norm conventions are those of the previous checks.

Neither column can vanish. If \(T_A=\kappa T_M\), both \(\alpha,\beta\) must be nonzero: for either pure three-form pair exactly one of rows 5 and 13 is nonzero, while the metric has both or neither. Writing \(\lambda=|\kappa|^2\), the degree 13 and 5 rows give
\[
 |\alpha|^2=\tfrac{33}{80}\lambda |b|^2,\qquad
 |\beta|^2=\tfrac{45}{112}\lambda |b|^2.
\]
Rows 1 and 9 then give \(|a|^2=(77/80)|b|^2\) and \(c^2=(225/448)|b|^2\). Dividing the two normalizations gives precisely
\[
 \lambda=\frac{5521}{1824}.
\]
These rank-one magnitudes are all nonzero and can be realized as dependent columns: choose positive \(c\) and a phase for \(\kappa\); solve successively for the phases of \(\beta,b,\alpha,a\) from rows 9,5,13,1. This construction works with the fixed phases of the coupling constants. In the opposite chirality use the real conjugates, not independently chosen phases.

But on the archived old arrow \(F=(\sqrt6,\sqrt{14})\), rank-one compatibility would require \(\kappa=\sqrt{14/6}\) exactly, and \(5521/1824\ne 7/3\). This excludes every rank-one point. Rank two, by contrast, always permits a positive part \(A\) of the embedding with \(A^\dagger(T_M,T_A)=F\). It satisfies
\[
 \|A\|^2\ge6/\|T_M\|^2\ge 6/4.
\]
The negative branch therefore has room to match the norm: choose \(B\) with \(\|B\|^2=\|A\|^2-1\ge1/2\) in its complex two-dimensional multiplicity space and conjugate it in the other chirality. Thus there is no further kinetic obstruction within these fixed signed branches. The lower bound \(1/2\) is a necessary bound, not a claimed optimal value. The old backward arrow follows from the same signed adjoint and both old forward maps, giving the fixed-charge isotropic remainder by subtracting the old bosonic closure from the full Clifford identity. Either pure positive three-form degree pair works with every metric choice by the row-support test.

## The mixed leakage keeps both signs

For compatible embeddings, the collective mixed gravitino Gram is \(T^\dagger T-F^\dagger F\). Its value on the metric unit vector is \(\|T_M\|^2-6\le -2\). On \(\ker F\) it is strictly positive because \(T\) has rank two. The two mixed multiplicity eigenvalues therefore have opposite signs, giving real inertia \((288,288,0)\) regardless of the phases or degree mixtures. This does not compute the other collective leakage channels for every degree mixture, nor a boost or nonzero-null extension.

The [receipt](../results/component_euler_action_signature_20261129/full32-w65-all-even-supports-rs-exact.json) reproduces the sparse calculations and the exact ratio mismatch. The [checker](../scripts/fk/seal_component_full32_w65_metric_multiplicity.py) pins the previous three-form and W65 receipts.
