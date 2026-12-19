# Complete collective old-boson leakage Gram for the W65 timelike embedding

29 November 2026.

For the sealed real \(\operatorname{Spin}(10)\)-equivariant timelike embedding with multiplicity space \(1_-\oplus10_-\oplus54_+\), the real \(5{,}600\)-dimensional collective source has leakage Gram inertia
\[
 (n_+,n_-,n_0)=(4128,288,1184).
\]
The **leakage map itself has rank \(5536\)**. Of the \(1184\) Gram-null directions, \(64\) are killed and the remaining \(1120\) map injectively into the radical of the realized auxiliary image. This result uses the same embeddings for the old forward map, its signed adjoint, and the auxiliary projection.

## Definition and reduction

Let \(C_{\rm ch}\) be the real charge space, \(B_{\rm old}=1\oplus54\oplus120\) the old even quotient, and \(P_F i_F=1\) the old odd inclusion and signed projection of the [W65 witness](physical-fk-full32-spin10-w65-uniform-line-20261129.md). The collective map is the linear extension of
\[
 L(x,b)=(1-i_FP_F)\Gamma_x i_B b,\qquad x\in C_{\rm ch},\quad b\in B_{\rm old}.
\]
The Gram is \(L^\dagger L=T^\dagger T-F^\dagger F\), where \(T(x,b)=\Gamma_xi_Bb\), \(F=P_FT\), and adjoints here denote the associated pairings. This is an indefinite Gram. Even though the Clifford relation and the old timelike bosonic closure make each fixed-charge image isotropic, that does not make the collective image isotropic.

The Weyl multiplicity test with dimensions exhausts the complex source. For one chirality, suppressing chirality labels on the outputs, \(S_+\otimes54=144\oplus720\) and \(S_+\otimes120=16\oplus144\oplus560\oplus1200\), with conjugate equations for \(S_-\). The two \(144\) series pair across the conjugates as in the [mixed calculation](physical-fk-full32-w65-mixed-rs-leakage-20261129.md). That calculation handles the mixed metric and three-form gravitino channels, the metric \(720\) pair, and the two trace channels. It leaves only the three-form \(560\) and \(1200\) pairs. Neither has an old odd target, so \(L=T\) on them.

## Exact remaining channels

The three-form's degree-two and degree-fourteen components occupy the scalar negative and symmetric traceless positive branches. For unit old three-form norm these branches have squared norm magnitudes \(2/5\) and \(7/5\), respectively. The \(10_-\) branch has no old even input. For the two remaining channels, the degree-one polarized outputs have no matching type, so only creation to degree three and its real conjugate contribute. In the scalar Fock branch \(\Lambda^3 S_+\) is the \(560\). In the \(54_+\) branch of this Fock degree, \(560\) and \(1200\) each appear once.

Let \(h_A\) be the positive-branch three-form highest vector, of squared norm \(63/5\) in the rational weight coordinates. The finite raising and trace systems have sizes \(32,48,18\) in the three weight spaces and ranks \(31,47,17\). The resulting entries for polarized creation on \(h_A\) are:

| Dimension | \(\langle h_{\rm out},\epsilon_x h_A\rangle\) | \(\|h_{\rm out}\|^2\) | Squared projection of the unit product input onto this source channel | Positive branch Gram on the unit channel |
|---:|---:|---:|---:|---:|
| \(560\) | \(-27/5\) | \(81/10\) | \(1/3\) | \(6/5\) |
| \(1200\) | \(9\) | \(9\) | \(1\) | \(1\) |

For \(1200\) the tested product is itself the highest vector. For \(560\), the scalar Fock model of the source three-form identifies its highest vector with the unique exterior degree-two monomial of that weight. The chosen third mode wedges it into the unique highest degree-three monomial. The wedge map \(w:S_+\otimes\Lambda^2S_+\to\Lambda^3S_+\) obeys \(ww^*=3I\): each degree-three monomial has three orthogonal signed splittings. Thus the unit product, whose wedge has squared norm one, has squared source-channel projection \(1/3\). Each positive Gram entry is \(7/5\) times the squared overlap divided by the output norm squared, the input highest norm squared, and the product's squared projection. The real-pair factors are those of the original W65 normalization.

The scalar negative branch contributes \(-3(2/5)=-6/5\) to the \(560\) and zero to the \(1200\). The \(560\) signed Gram therefore vanishes while the actual \(560\) map is injective: the projection to \(54_+\) has positive Gram \(6/5\). The \(1200\) signed Gram is \(+1\).

## Inertia, map rank, and the auxiliary signature bound

| Real source sector | Positive | Negative | Gram radical | True kernel |
|---|---:|---:|---:|---:|
| Metric \(720\) pair | 1440 | 0 | 0 | 0 |
| Mixed metric and three-form vector-spinor | 288 | 288 | 0 | 0 |
| Three-form \(1200\) pair | 2400 | 0 | 0 | 0 |
| Three-form \(560\) pair | 0 | 0 | 1120 | 0 |
| Scalar and three-form trace channels | 0 | 0 | 64 | 64 |
| **Total** | **4128** | **288** | **1184** | **64** |

The total Gram trace in the unit source coordinates is \(1440+2400+288(-5-25/3)=0\), consistent with fixed-charge isotropy. The actual image of \(L\) has a nondegenerate part of inertia \((4128,288)\) and a \(1120\)-dimensional radical. Any nondegenerate signed odd auxiliary space carrying this same realized image must have at least \(5248\) positive and \(1408\) negative directions. Indeed, after splitting off the nondegenerate part, the complement must contain a totally isotropic space of dimension \(1120\), and each of its signs must have dimension at least \(1120\).

This is the complete collective old-even leakage calculation for this timelike embedding. It does not determine a minimal auxiliary representation, full auxiliary closure for a replacement architecture, a Lorentz-covariant continuation, or the nonzero-null spectrum.

The [exact receipt](../results/component_euler_action_signature_20261129/full32-w65-complete-leakage-exact.json) pins the W65 and mixed-block input hashes. The [checker](../scripts/fk/seal_component_full32_w65_complete_leakage.py) constructs the three exact small systems without assembling the ambient Fock matrices or the dense collective Gram.
