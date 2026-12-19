# The sole ordinary descent line cannot be repaired by an independent scale choice

19 November 2026. The exact generic ordinary descent kernel of the corrected 77-column family is

$$
\left\langle X\right\rangle,\qquad
X=8A_1-4A_2-A_{15}+A_{16}+A_{17}-A_{18}.
$$

The previous exclusion checked the canonical scale completion. The result here permits **any** scale coefficient regular at the pinned nonzero null momentum, even without requiring that coefficient itself to obey scalar-gauge descent. The ordinary strict frame and scale readouts and the unchanged full-superfield descendant are kept fixed.

## The scale four-form forces its radical Hessian to vanish

At \(p_0=1, p_{a>0}=0\) in the primal B5 chart, the active \(D_0,\ldots,D_{15}\) generate the 256-state Fock matrix algebra. The radical \(D_{16},\ldots,D_{31}\) is exterior and anticommutes with every active \(D\). The exact scale-only three-form extraction was replayed from the pinned 45,705-term formal plan. Restricting the potential to the kernel of the momentum covector gives 120 independent ordinary four-form rows: 84 transverse cubic coordinates and 36 with one null direction.

Each of the 84 transverse rows is a combination of one active and one radical derivative. Write \(u_r=D_r\Psi\) for the sixteen radical derivatives of an arbitrary scale coefficient. In one active spin module, the actual transverse equations give 32 independent blocks of 128 columns on the \(16\cdot256=4,096\) coordinates of \(u\). Their combined rank is exactly **4,087**. Nonzero Gaussian minors give the lower bound, and nine lifted rational Gaussian vectors with distinct free coordinates satisfy **all** the transverse rows literally.

The transverse operators commute with each radical derivative. For each radical label \(s\), the row \((D_sD_r\Psi)_r\) must therefore lie in that nine-dimensional first kernel. There are \(16\cdot9=144\) coefficients to test. Antisymmetry and zero diagonal in \(r,s\) have full rank **144**, even before adding the 36 scale four-form rows containing two radical derivatives. The selected minor is independently reassembled over the same good field; the first-kernel basis is verified in characteristic zero. Hence \(D_sD_r\Psi=0\) for every pair whenever the scale four-form is zero, on every copy of the active module.

In the ordered PBW algebra this confines \(\Psi\) to radical degrees 15 and 16. Every one of the 228 ordered words in the first literal scale Rarita covector contains a radical derivative. Radical derivatives cannot contract on this fibre, so any Rarita response of a scale with zero four-form begins at **radical degree 16**. The other tested Rarita covectors have the same lower bound.

## The literal frame witness cannot be canceled

The entire literal frame four-form of \(X\) is zero at the reference null momentum. Its literal strict frame Rarita has the coefficient \(2816/3\) on the PBW mask `0x81ff7e00`, which has **radical degree 10**. The unchanged descendant forces both polynomial matter curvatures to be identically zero off shell: the independent timelike prolongation gives zero matter curvature on an open set, and polynomial continuation then applies.

If adding a scale could meet that identity, its own four-form would have to be zero on this null fibre. Its Rarita output would then start at radical degree 16 and could not change the nonzero degree-10 coefficient. This rules out **all regular scale completions** of the remaining line under the frozen strict readouts and unchanged descendant, not just the canonical scale choice. It does not rule out a changed descendant, additional fields, or different extraction maps.

## Exact scale-only matter kernel on the same fibre

The nine-dimensional transverse kernel is the complete grade-15 scale four-form kernel per active-module copy. At grade 15, the map taking the sixteen radical derivatives identifies that grade with all sixteen active-valued components; all grade-16 scale fields have zero four-form. The degree-15 Rarita restriction was checked on all nine rational lifts. The first Rarita covector already has **rank nine** on them, so the simultaneous scale-only matter kernel consists exactly of the top radical degree. On the regular null PBW algebra the dimensions are **67,840** for the scale four-form kernel and **65,536** for the scale four-form and Rarita kernel. These are operator-space dimensions, not physical polarizations. The ordinary metric still sees the independent conformal scale.

Receipts and replay: within `B5-10001-correction/ordinary-null-weyl-77/full-direct-joint-77/no-arbitrary-scale-completion/`, `G4-scale-rows.json`, `scale-hessian.json`, `exact-scale-matter-kernel.json`, and `sealed.json`. These are separate from the continuing canonical cubic replay.

The [exact-shell continuation](physical-fk-corrected-77-ordinary-normal-smith-20261119.md#no-arbitrary-scale-repairs-the-operator-on-the-exact-smooth-null-shell) also excludes repair by an arbitrary scale using the unchanged descendant at the nonzero null point itself. It uses radical annihilation of the target rather than vanishing of the four-form on a nonnull open set. The same note classifies the normal-jet operator kernel with canonical compensation and with the complete ordinary Einstein test.
