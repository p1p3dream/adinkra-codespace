# The frozen raw \(N=8\) extraction on the polynomial spinor source

1 December 2026. Let \(j\) be the [frozen 18-symbol extraction](scalar-superfield-pure-spinor-raw-n8-m2-fixed-hit-20261201.md), and let \(L(\Psi)=\sum_a D_a\Psi_a\) be the [archived spinor presentation](physical-fk-scalar-source-origin-20261119.md). This establishes a global polynomial gauge-invariant field map \(jL\) and a local lift of the witness input. It does not establish a source equation or source wave.

## Common Clifford and grading conventions

Use the derivative algebra over \(\mathbb Q(i)[p_0,\ldots,p_{10}]\), with \(\{D_a,D_b\}=2B_{ab}(p)\). The spinor labels are unchanged between the two archives; the central momentum coordinates are not. Write the original spinor-source bracket coefficients as \(B^{\rm src}_{w}\) and the raw extraction coefficients, read as \(C\Gamma_j\) from its pinned fixture, as \(B^{\rm raw}_j\). The exact change is
\[
 B^{\rm src}_{f(j)}=\zeta_j B^{\rm raw}_{j},\qquad
 p^{\rm src}_{f(j)}\longmapsto p^{\rm raw}_j/\zeta_j,
\]
with
\[
 f=(10,1,3,5,7,9,0,2,4,6,8),\qquad
 \zeta=(-i/2,-i,-i,-i,-i,-i,i,-i,i,-i,i).
\]
The checker compares all 11,264 entries, including zeros and the normalization from anticommutator to \(B\). The 192 nonzero entries also match the sums of the derivative weights, in doubled spin-weight conventions. The \(\lambda\) slots keep the dual variance used in the extraction. This is an exact complexified coordinate join, not a new Majorana reality comparison.

The PBW action is left multiplication by \(D\) with the pinned graded right \(Q\) convention, so the left maps extend across the same right Morita factor. No exchange of left with right action is needed. With \(D\) of weight one and \(p\) of weight two, \(L\) uses the weight-one shift and \(j\) has weight 13 at pure-spinor degree three. The polynomial composite thus has weight 14 in the same counting. The local right inverse below has weight \(-1\) and undoes the shift of \(L\).

## Global identity on the literal source gauge

For a literal symmetric column \(M\) the source shift is \(G(M)_a=\sum_b M_{ab}D_b\). Hence at every momentum, before any localization,
\[
 L G(M)=\sum_a M_{aa}B_{aa}+
               \sum_{a<b}2 M_{ab}B_{ab}.
\]
The original charge-normalized matrices were used, not a substitute null-frame kernel. All 55 literal two-form and 462 literal five-form columns give zero in all eleven raw momentum coefficients. The eleven vector columns were checked as nonzero controls against their transported archived scalar traces. The polynomial identity is therefore
\[
 L(G_2,G_5)=0,\qquad (jL)(G_2,G_5)=0
\]
by composition in the PBW algebra and then in the pure-spinor target. The second identity does not require expanding or changing the frozen \(j\). The archived all-order theorem gives \(\ker L=\operatorname{im}(G_2,G_5)\) and \(\operatorname{im}L\) equal to the scalar augmentation ideal. These are source gauges preserving \(L\), not the target incoming arrow \(d_2\), not independent ordinary two-form or gravitino gauges, and not the previously rejected selector gauge.

## Explicit regular lift on the null chart

Put \(t=p^{\rm raw}_1\) and use the chart \(t\ne0\), containing the reference null point \(t=1\), all other raw momentum coordinates zero. In the unadapted spinor basis the active block is \(-tH\), the radical block is \(p^{\rm raw}_6 H\), and \(H_{ab}=(-1)^{\operatorname{popcount}(a\mathbin{\&}5)}\delta_{a+b,15}\) for \(a,b=0,\ldots,15\). If \(X\) is the radical-active block, the checker verifies the polynomial matrix identity
\[
 X(-H)X^{\mathsf T}=-H\left((p^{\rm raw}_0)^2+\sum_{w=2}^5p^{\rm raw}_{w}p^{\rm raw}_{w+5}\right).
\]
Thus the Schur complement is \(H(p^{\rm raw})^2/t\). On the null chart the adapted generators
\[
 \rho_a=D_a-\sum_b\bigl[X(-tH)^{-1}\bigr]_{ab}D_{16+b}
\]
are exterior and anticommute with the active generators. At the reference point they are exactly the archived radical labels. Use the active Fock realization with the same creator signs, and multiply its annihilator coefficients by \(t\). This gives an explicit regular extension \(U_*(p)\) of \(u_{44}+u_{84}\): keep the archived even Fock and radical-octad coefficients in these adapted coordinates. Equivalently in the PBW left ideal, use the vacuum projector \(\prod_{a=0}^7 D_{16+a}D_{31-a}/(-2tH_{a,15-a})\), followed on the left by the ordered creators for the Fock state and on the right by the adapted exterior word. The right spectator is unchanged; the construction works before or after restoring that factor.

There is a short section formula on this chart because \(\{D_{16},D_{31}\}=-2t\):
\[
 \Psi_{*,16}=-\frac{D_{31}}{2t}U_*,\qquad
 \Psi_{*,31}=-\frac{D_{16}}{2t}U_*,\qquad
 \Psi_{*,a}=0\quad(a\ne16,31).
\]
Then \(L\Psi_*=U_*\) identically. The receipt verifies all 12,896 coefficients of the common input in the local Fock and octad basis, with 6,448 nonzero contributions in each spinor component. At the reference momentum, \(jL\Psi_*=j(u_{44}+u_{84})\), so the preserved 47/31-row certificate gives the same closed and non-exact pure-spinor class. No claim is made that this chosen extension is closed at every point of the chart.

The formula for the section divides by \(t\) and chooses a pair of spinor labels. It is regular on the specified chart only, and is not claimed to be a global Lorentz-covariant section. The composite \(jL\) and its gauge identity do not use this division and are global polynomials. Localizing makes the augmentation ideal the whole scalar algebra; the displayed section splits \(L\) there, so null specialization on this chart creates no extra kernel modulo the declared \(G_2,G_5\). This does not alter the archived origin defect.

## Missing equation-stage comparison

What is still missing is an independently specified source Euler arrow \(E_\Psi\) annihilating the actual source gauge, together with a compatible equation-stage map \(j_4\) into the target degree-four stage, satisfying
\[
 d_3(jL)=j_4 E_\Psi.
\]
A legitimate source wave must solve that source equation, and the induced map must be checked on the actual source solution quotient and wave spectrum. The known equality \(d_3jL\Psi_*=0\) at the reference momentum is only a statement about a particular target image. Declaring \(d_3jL\) itself to be the source kinetic would not supply an independent equation or establish its spectrum.

Replay from the repository root:

    python3 scripts/offshell11/certify_raw_n8_spinor_source_lift.py
    python3 scripts/offshell11/verify_quartic_pure_spinor_raw_n8_m2_fixed_hit.py

The first replay is subsecond on one local CPU core and reproduces the [exact receipt](scalar-superfield-pure-spinor-raw-n8-spinor-source-lift-20261201.json) byte for byte. SHA-256: 4461da202ba90f121815b9a914e520445cd60895a49dd8d433983516dab63a01.
