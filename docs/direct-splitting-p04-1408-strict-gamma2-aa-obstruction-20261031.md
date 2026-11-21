# Bounded W1408 strict-source obstruction in the hook A-A block

**Status: exact producer receipts and independent replays passed.** This is a
fixed-degree, fixed-presentation statement, not a no-go theorem for 11D
off-shell supergravity.

Let the displayed ten-copy bosonic auxiliary be (A), with its 352-rank
polynomial gauge image (K_A=\operatorname{im}XK_\psi). Keep its frozen
old-fermion return (Y_{\rm old}), and add any finite number of copies of the
gamma-traceless two-form spinor (W_{1408}). For each copy, require a
momentum-linear Lorentz-equivariant source map (U:A\to W_{1408}) satisfying
the **strict** condition (U(K_A)=0). Permit any constant equivariant return
(W_{1408}\to A). Test the hook429 component of the auxiliary anticommutator
at (p=e_0), ordered charge pair ((0,0)), modulo the displayed (K_A).

## Complete relevant source sector

The exact B5 inventory gives 20 degree-one (A\to W_{1408}) Hom channels
across the ten copies. The source-gauge bilinear of each auxiliary copy is a
(C\Gamma^{(k)}) matrix. Only three copies have grade (k=2): form11-X1
has Hom dimension one, form165-X0 has dimension three, and hook429 has
dimension three. All other copies have grades 0, 1, 3, or 4. The exact
Clifford Gram check covers all 562 (C\Gamma^{(k)}) matrices for (0\le k\le4):
every distinct matrix is orthogonal, including all cross-grade pairs. A
single-entry sign mutation breaks orthogonality. Consequently their gauge
responses cannot cancel a grade-two response.

Order the seven grade-two channels as
((H_1,H_2,H_3,F_1,F_2,F_3,V)), where (H) is hook429, (F) is
form165-X0, and (V) is form11-X1. Four independently verified all-charge
source-zero combinations are

\[
\begin{aligned}
U&=(1,-1,1,0,0,0,0),\\
F_4&=(0,0,0,1,-1,1,0),\\
M&=(-1/9,1/10,0,-7/9,1,0,0),\\
V_c&=(-1/27,0,0,20/27,0,0,1).
\end{aligned}
\]

These are linearly independent, with one exact (4\times4) minor (2/9).
Three saved full-gauge response rows have a (3\times3) minor (-2/27)
on ((H_1,H_2,F_1)). Therefore the complete seven-channel strict source
kernel has dimension exactly four. On a pure hook429 input (F_4) vanishes,
leaving only (U,M,V_c). Other auxiliary source copies vanish on that input.
The exact inventory gives a unique constant (W_{1408}\to\text{hook429})
return Hom, so any number of (W_{1408}) copies contributes only a linear
combination of these three hook paths.

## Fixed-pair quotient obstruction

For each projected pure-hook source basis vector, evaluate the frozen old
(X_0Y_0) target, the three new path targets, and the translation identity,
then reduce each by the exact 55-rank hook projection of (K_A(e_0)).
Five source-target coordinate pairs give the following rational rows, ordered
as ((\text{old},U,M,V_c,-\mathrm{id})):

| Source index | Target index | Five entries |
|---:|---:|---|
| 0 | 55 | (729/10,0,0,24,0) |
| 10 | 65 | (320,0,560/243,12800/729,0) |
| 55 | 55 | (-1701/2,-1440,72,0,-27) |
| 56 | 65 | (-580,800/9,-1360/243,-6400/729,0) |
| 74 | 89 | (-90,0,-40/9,0,0) |

Their exact determinant is (-56{,}320{,}000\ne0); a one-entry mutation
changes it. Thus the frozen old target is not a linear combination of the
three strict (W_{1408}) paths, translation, and the displayed gauge image.
This excludes closure of this **one fixed hook A-A block** under the stated
degree, gauge, representation, and frozen-law assumptions, even with any
finite number of (W_{1408}) copies.

## Necessary return-gauge relaxation

The strict source condition is stronger than necessary for an auxiliary
(W)-gauge graph. A weaker fixed-pair condition is that the composite
hook return (YU) send (K_A) into the hook projection of (K_A).
The exhaustive exact screen of all 1,024 joint gauge generators and every
hook quotient coordinate gives response rank two on the seven grade-two
source channels, with exact (2\times2) minor (-224000/27). Its kernel
has dimension five, one more than the strict kernel. An additional line is

\[
E=(-8/7,36/35,0,1,0,0,0).
\]

On a pure hook input, only its first three coefficients matter, and
(E_{\rm hook}=(72/7)M_{\rm hook}) **as an operator**, before any quotient.
The extra return-gauge-compatible line therefore adds no new hook A-A path.
The independent full 605-source/8,786-row quotient replay confirms rank five
in columns ((\text{old},U,M,V_c,E,-\mathrm{id})); its unique relation is
((0,0,-72/7,0,1,0)). The frozen old column remains independent.

Thus the same fixed-pair obstruction holds under the **necessary** condition
(YU(K_A)\subseteq K_A) in the hook quotient, even if (U(K_A)\ne0) and a
nonzero (W)-gauge graph is contemplated. It does not exclude enlarging the
gauge image in (A), other fermion representations, different momentum
degrees, modified old laws, or coupled equations/constraints. No full
32-charge complex or irreducibility result follows.

## Reproducible receipts

- `results/direct_splitting_p04_aux_mixed_h3_20261031/new_fermion1408_gamma2_completeness.json`, SHA-256 `be98b725d2dfc3394b176d5a8cc66c85df3b3a120e360458344a66956d6655e3`.
- `results/direct_splitting_p04_aux_mixed_h3_20261031/new_fermion1408_gamma2_aa_span.json`, SHA-256 `aa3b2feb48ad727e4196dec3798edc32748239d9dd28778d14a9dd26417eb7be`.
- Independent completeness audit `results/direct_splitting_p04_aux_mixed_h3_20261031/new_fermion1408_gamma2_completeness_independent_audit.json`, SHA-256 `80b9253c39e0a75b76c2f150a64a0e7ef9f531ed8766ed79818c5fcb69b0e87d`.
- Independent five-row quotient replay `results/direct_splitting_p04_aux_mixed_h3_20261031/new_fermion1408_gamma2_five_row_independent_audit.json`, SHA-256 `2d44be42bf0f37897ef4ded74d79c1213b0f7f07493f937f32f2718dde9ccc79`.
- Return-gauge screen `results/direct_splitting_p04_aux_mixed_h3_20261031/new_fermion1408_gamma2_composite_gauge.json`, SHA-256 `877430c36eb844fdf0044c553981cd73b8b6cf84af8ad347286b5a94dfdfdc24`.
- Relaxed A-A screen `results/direct_splitting_p04_aux_mixed_h3_20261031/new_fermion1408_gamma2_relaxed_aa.json`, SHA-256 `6f7c856fb0332ae85b6da2fd380574301e3645a599302006f733963c84b15313`.
- Independent relaxed replay `results/direct_splitting_p04_aux_mixed_h3_20261031/new_fermion1408_relaxed_gamma2_independent_audit.json`, SHA-256 `25bd68123c3f4f3c967340f4c5ac8ad76967769b4b8166bc6044370ed25d074b`.
- `results/direct_splitting_p04_aux_mixed_h3_20261031/new_fermion1408_hook_form165_source_kernel.json`, SHA-256 `0208cf92d4773a35667a9d0d11bc412c3eb89038726847bd0472fe7f928fc245`; independent all-charge replay SHA-256 `5eb91ff50edc5b465774b7c71c92c348e5313f0916f15e4b2b8038623a105e1f`.
- `results/direct_splitting_p04_aux_mixed_h3_20261031/new_fermion1408_form11_mixed_source_descent.json`, SHA-256 `815f3bbea0c33a84f3b0c10847d9f798010b25ad977da0be95438df0b2a7669c`; independent replay SHA-256 `d05c1da7d2e0a882ca84f3801c6b6dd662684b85a4e4d1d6bd3b9fa6f286783e`.
