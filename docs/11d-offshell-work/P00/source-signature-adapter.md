# Signature-aware linearized source-arrow adapter, complexified candidate

Date: 2026-10-28. Status: exact scalar consistency in a chosen complex realization that now satisfies all gamma and Dirac-bar conventions printed in Part II. The real field/parameter, Fourier and complete anticommutator joins remain open. This does not promote P00. `part2-conventions-v1.json` checks the chosen 32-state realization; `source-scalar-adapter-v2.json` checks both interaction-sign branches and a flux-sign mutation over `Q(i,sqrt(2))`. The earlier v1 scalar receipt treated a source-incompatible `chi=1` case as primary and is superseded for source attribution.

## Primary conventions now fixed

The authors' longer [Part I](https://arxiv.org/abs/0901.3651), §2, PDF p. 4, explicitly states `sigma=(+,-,...,-)` and that square and round index brackets are **unweighted**. This is opposite to the frozen array metric `eta=(-,+,...,+)`. [Part IV](https://arxiv.org/abs/0901.4860), Eqs. (6) and (8), PDF p. 2, independently shows factors 2 and 3 in the gauge adjoints. The direct component laws are Part IV Eqs. (236)-(238), PDF pp. 39-40. Eq. (237) gives metric `-1/8 gamma^2 partial_[h]` and flux `i ktilde/9 (gamma^3 F - gamma_5 F/8)`. Eq. (235), PDF p. 38, and Part I Eq. (130), PDF p. 22, show that the linearized boson-only `hat F` is the flat exterior derivative of the original three-form. These direct component laws avoid extracting the physical gravitino variation from the purely imaginary antifield in the shorter [arXiv:0903.0259v1](https://arxiv.org/abs/0903.0259).

The two read-only verifiers in `source-arrow-structural-join.md` checked all 31,223,808 frozen BF and `six_FB` integer coefficients against those tensor patterns **after formally identifying gamma words**. [Part II](https://arxiv.org/abs/0901.3954), §2, Eqs. (3frs2)-(3frs7), adds the missing matrix conventions: all paper gamma matrices are purely imaginary; time gamma is Hermitian and antisymmetric, spatial gamma matrices are anti-Hermitian and symmetric; `bar psi=psi^dagger gamma_0`; and the paper's charge-conjugation matrix is `mathcal C=-gamma_0`. The chosen `Gamma_P^a=i Gamma_I^a` realization satisfies all 121 Clifford-pair equations, 11 transpose laws, 11 Hermiticity laws and the stated bar/charge matrices exactly, as recorded in `part2-conventions-v1.json`. This is an explicit **permitted realization** of the paper conventions, not a claim that the authors printed 32-by-32 numerical matrices.

The displayed arrow factors below set the paper's deformation parameter `lambda=1` as a normalization of the linearized supersymmetry generator. Restoring a general nonzero `lambda` multiplies all four source arrow factors by `lambda` and changes the required parameter scale. No nonlinear statement follows from this choice.

## Explicit complex Clifford phase

In that chosen complexified realization, take the paper's raised gamma matrices and the matrix in the Dirac bar to be, with `bar(epsilon)=epsilon^T C_P` for coordinate-real Majorana spinors in the same index order as the arrays:

```text
Gamma_P^a = zeta Gamma_I^a,  zeta=i,
sigma=-eta,  C_P=chi C_I,  chi=-i,
```

Here `C_P` is the **Dirac-bar matrix**, not Part II's separate charge-conjugation matrix `mathcal C_P=-Gamma_P,0=+i C_I`. Then `Gamma_P,a=-zeta Gamma_I,a`; a raised rank-`r` gamma word contributes `zeta^r`, while a lowered rank-`r` word contributes `(-zeta)^r`. The four direct physical source arrows, expressed on frozen tensor/gamma patterns before field and Fourier scaling, have these exact factors:

| Arrow | Source coefficient relative to frozen unscaled arrow |
| --- | --- |
| Metric BF | `A=-i chi zeta/8` |
| Three-form BF | `B=-chi ktilde` |
| Metric FB | `C=-1/2` |
| Three-form FB | `D=2i zeta ktilde` |

For the three-form FB factor, both the five-gamma and three-gamma terms acquire the same `-zeta`: `(-zeta)^5=-zeta`, `zeta^3=-zeta`, and raising all four field-strength indices is unchanged because `sigma^4=eta^4`. This preserves the full 20,444,160-coefficient structural identity. The unweighted bracket is essential for the metric FB factor.

## Scalar consistency across all four arrows

Write `h_I=a h_P`, `A_I=b A_P`, `psi_I=c psi_P`, `epsilon_I=d epsilon_P`, and `partial=s p`. Equality to the frozen BF/FB maps requires

```text
a A/(c d)=1,   b B/(c d)=1,
c s C/(a d)=1, c s D/(b d)=1.
```

The first three equations give

```text
b/a = i zeta/(8 ktilde),
c/a = -i chi zeta/(8 d),
d^2 = i chi zeta s/16.
```

Using the paper's interacting branch `ktilde^2=-1/32`, the fourth equation follows **exactly**: `c s D/(b d)=1`. This is an algebraic consistency check across all four arrow types in a representation that now satisfies the printed Part II gamma and bar conventions. It is stronger than the earlier same-signature, unit-weight ratio, which is superseded as a physical candidate. It is not a real source-normalization certificate because the Fourier substitution, Grassmann/Majorana reality of the fields and parameters, and action/Euler joins remain open.

The relative form/metric scale is a concrete reality warning. With `zeta=+/- i` and `ktilde=+/- i sqrt(2)/8`, the formula `b/a=i zeta/(8 ktilde)` is always purely imaginary (`+/- i/sqrt(2)`). Therefore a **naive scalar-only map with both paper and frozen metric and three-form coordinates declared real** cannot realize this complexified adapter. For the displayed `s=i` Fourier branch, the checked solution also has `d=i/4`, so declaring both supersymmetry-parameter coordinate bases real would fail the same naive scalar test. A nontrivial real-structure, Fourier or tensor-field convention change is required; this is not a no-go for real 11D supergravity because those source-to-basis identifications have not been fixed.

In particular, coefficientwise reality at one formal momentum is not the reality condition on a Fourier transform of a real field: opposite momenta are conjugate. Under the usual Grassmann `*` anti-automorphism, conjugating a product of two real odd variables reverses their order and introduces a minus sign. Thus an explicit `i` on an odd bilinear can be compatible with a real even variation. Neither convention has been built into the formal `Q[p]` import, so the imaginary `b` and `d` scales above cannot by themselves settle the physical reality question.

`grassmann-reality-branch.md` now checks that observation across all relevant independent gamma words. Under the **chosen** ordinary Grassmann anti-automorphism and coordinate-real physical odd parameter and gravitino, the printed linearized laws have a consistent candidate parity assignment with real metric/gravitino variation and **imaginary** source three-form variation. This makes the imaginary three-form scale compatible with a real frozen three-form at the level of field parities. It is not evidence that the paper imposes that star convention or that the complete action, ghosts, Fourier modes and frozen fields share the required real structure.

`real-structure-transport.md` carries that candidate parity assignment through both formal Fourier signs and both interaction signs. It finds internally consistent field, odd-parameter, gauge-parameter and translation parities for all four branches. In particular, `s=+i` keeps the internal component fields real but makes its odd parameter imaginary, which is compatible with real bosonic variations under the chosen anti-automorphism. This is a parity-level conditional bridge, not a termwise real source equivalence or a selection of the paper's Fourier convention.

The same chosen star makes each displayed term class in Part IV Eq. (233) formally real: `interacting-action-star-parity-v1.json` checks the missing rank-six bilinear matrix phase and the spin-connection, hatted-field-strength, kinetic, Pauli/Yukawa and Chern-Simons parity products. This narrows the action-reality question but does not pin the paper's star convention, verify nonlinear invariance, or establish a common normalized real action with the frozen arrays.

For a concrete source-compatible complex algebra check, choose `zeta=i`, `chi=-i`, `s=i`, `ktilde=+i sqrt(2)/8`, and `a=1`. Then one solution is

```text
d=i/4,
c=-1/2,
b=i/sqrt(2).
```

Direct substitution satisfies all four equations for both choices of the `ktilde` sign if `b` changes sign with it. `scripts/offshell11/verify_source_scalar_adapter.py` checks these equations exactly in the four-dimensional rational basis `[1,i,sqrt(2),i sqrt(2)]`; `source-scalar-adapter-v2.json` records zero residuals for both branches and a detected flux-sign mutation. Its `chi=1` branch is retained only as an algebraic control: it does **not** use the printed Part II Dirac bar. These values are **not** asserted to map the paper's Majorana-real fields and parameter to the frozen real basis. They require the algebraic extension `Q(i,sqrt(2))`, while the P01 internal reference core currently implements `Q` and `Q(i)` only. The internal formal import over `Q[p]` can remain phase-free; an eventual physical adapter needs an exact algebraic-extension representation or a separate externally checked conversion certificate.

`real-spinor-intertwiner-boundary.md` now certifies that the even frozen gamma words span `Mat(32,R)`, so a constant real-linear spinor intertwiner in the fixed basis must be scalar. Under the additional, unproved assumption that both parameter bases are coordinate-real and identified directly, no non-scalar real spinor similarity can rescue the `s=+i`, `d=i/4` branch. This is a conditional boundary, not a physical exclusion; the `s=-i`, `d=1/4` branch passes this parameter test but leaves the gravitino and three-form reality questions open.

A text audit of the pinned primary Parts I, II and IV found no explicit Fourier, momentum-space or plane-wave convention. The choice `s=i` here is therefore an adapter convention, not a phase quoted from those source equations. Any real-space equivalence must state its transform rule and how opposite momentum modes are paired.

`fourier-sign-branches-v1.json` now tests both formal choices `s=+i` and `s=-i` with both signs of `ktilde`. For `s=-i`, an exact solution has `a=1`, `b=+/- i/sqrt(2)`, `c=-i/2`, `d=1/4`; the four arrow equations and conditional source ghost-translation equation still vanish. Thus changing the Fourier sign moves the imaginary scalar from the supersymmetry parameter to the gravitino field, while the three-form scale remains imaginary. The same formal free-action coefficients `-1/2,-1,-2` arise in both branches. This is an algebraic branch check, not a source-chosen Fourier convention or real-equivalence certificate.

The other global Clifford sign `zeta=-i` changes the chosen Dirac-bar phase with it to `chi=+i`, so `chi*zeta=1` remains fixed. In the displayed scalar equations, the metric-arrow and translation factors stay unchanged, the two flux-arrow factors change sign, and changing `b` to `-b` restores all four arrow equations. The free gravitino kinetic prefactor is likewise unchanged because `chi*zeta^3=-zeta^4=-1`. `clifford-phase-branches-v1.json` now independently checks both chosen 32-by-32 matrix realizations against all printed Part II Clifford, transpose, Hermiticity and Majorana-row matrix laws, including a wrong-entry control. This closes the matrix-sign check only. It does not identify a physical real structure or independently replay every source-arrow tensor under the second sign.

The frozen 32-state payload satisfies `C_I=-Gamma_I^0`; `source-bf-metric-fb-v1.json` checks it. Part II now explicitly fixes the Dirac bar and `mathcal C=-gamma_0`, so in the chosen coordinate-real realization `C_P=Gamma_P,0=-i C_I` and `mathcal C_P=+i C_I`. This removes the formerly free **bar-matrix phase** from this chosen source representation. It does not make the three-form scale real or settle how Grassmann and Majorana reality is transported by the full field map.

Part II's [printed Eq. (6)](https://arxiv.org/pdf/0901.3954) is a **row-spinor** formula, `psi^c=(mathcal C psi)^T`, not a displayed antilinear column map. Together with its printed `bar psi=psi^dagger gamma_0`, `mathcal C=-gamma_0` and antisymmetric `gamma_0`, the chosen numerical basis has `mathcal C^T=gamma_0`. Consequently the two printed rows agree for coordinate-real spinor components, and conversely their equality forces coordinatewise reality because `gamma_0` is invertible. `source-majorana-row-v1.json` checks all 1,024 matrix entries and an imaginary-spinor negative control. This clarifies the **conditional** coordinate-real interpretation used above; the paper does not explicitly state in these equations that `bar psi=psi^c` is being imposed as the Majorana condition. It still does not provide a real source-to-frozen field and parameter map.

The odd Clifford volume makes the reality distinction precise. The frozen matrices obey `Gamma_I^0 Gamma_I^1 ... Gamma_I^10=-I_32`, checked directly in `signature-volume-v1.json`. In the chosen `Gamma_P=i Gamma_I` realization the corresponding volume is `+i I_32`. An **ordinary antilinear map commuting with every individual** `Gamma_P^a` would have to fix this central volume, while antilinearity sends `i I_32` to `-i I_32`; such a map cannot exist. This is not an obstruction to a real 32-component **Spin** module or a Majorana condition: every even product `Gamma_P^a Gamma_P^b=-Gamma_I^a Gamma_I^b` is real in this basis. The physical reality test must therefore be formulated on the even Lorentz action and the complete boson-fermion transformations, not by demanding that all eleven paper gamma matrices be real or commute with coordinatewise conjugation.

Within the **declared complexified model compatible with the printed Part II conventions** `Gamma_P=i Gamma_I`, `C_P=-i C_I` for the Dirac bar, `partial=i p`, `lambda=1`, and either printed `ktilde` branch, the full structural checks plus these exact scalar equations give equality of all four field-to-field BF/FB arrows after the displayed diagonal field/parameter scaling. The source and internal free gauge incidences also match if the gauge parameters are scaled as `xi_I=a s xi_P`, `Lambda_I=b s Lambda_P`, and `epsilon_gauge,I=c s epsilon_gauge,P`, using the now-pinned unweighted brackets. This is a bounded complex algebraic witness for the linearized arrow formulas, not a real Majorana equivalence, full gauge-complex lift, Euler/action join, off-shell closure or irreducibility result.

There is a conditional translation-normalization cross-check. Part IV Eq. (195), PDF p. 29, contains the diffeomorphism-ghost antifield term `-i eta*^mu bar(xi) gamma_mu xi/16`. Under the standard BRST extraction `s eta^mu=-(1/2) f^mu(xi,xi)`, this corresponds to `f^mu=(i/8) C_P Gamma_P^mu`. The frozen supercharge anticommutator uses `2 C_I Gamma_I^mu p_mu`. With `epsilon_I=d epsilon_P`, `partial=s p` and `C_P Gamma_P^mu=chi zeta C_I Gamma_I^mu`, equality requires `2d^2/s=i chi zeta/8`, exactly the `d^2` equation above. The exact receipt checks its cross-multiplied residual on both interaction branches. This tests the printed ghost coefficient against the proposed complex scale, not the complete real translation/gauge action.

## Remaining checks

1. Resolve the coordinate-real Majorana and Grassmann-adjoint interpretation of the printed bar and verify that the complete field/parameter transformation preserves the intended real structures. A different numerical paper gamma basis would require an explicit similarity; the chosen realization already satisfies every printed Part II matrix property.
2. Bind the Fourier convention and source supersymmetry parameter to the frozen translation-bilinear normalization, including the source ghost/commutator law.
3. Prove the real Majorana structure is preserved under the complete field/parameter map, or document the required real-basis rephasing.
4. Verify gauge-parameter rescalings, Euler operators, the free action and both interaction-sign branches in the same convention.
5. Re-run exact representative and negative-control entries after the complete adapter is specified. No physical source-equivalence claim precedes that gate.
