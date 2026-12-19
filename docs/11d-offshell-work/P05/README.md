# Four-charge positive control

Date: 2026-10-30. Status: **bounded positive control, not full P05 acceptance**.

The source is Becker, Butter, Linch III and Sengupta, [*Components of Eleven-dimensional Supergravity with Four Off-shell Supersymmetries*](https://arxiv.org/abs/2101.11671), version 3 (15 July 2021). The pinned PDF in `source/2101.11671v3.pdf` has SHA-256 `e910579e39907a281f07cd285524fc8b0bf1d60a4eaef1251fc8ac1c1644014d`. The paper's manifest algebra has four real supercharges and translations in the four-dimensional spacetime factor, with `SL(2,C) x G2` rather than full `Spin(10,1)` symmetry. Its table 3 gives 175|320 original off-shell gauge classes, 201|56 added auxiliary classes and 376|376 total. Those counts refer to the whole partial-off-shell construction, not the small control below.

The source TeX for version 3 was independently checked against the PDF for appendix A's derivative sign and appendix C.1-C.2c's exact `-1/4` and `2 partial_[i` coefficients. Its downloaded gzip archive has SHA-256 `23d9574555d84bac4f643b20705e1c09156cf28887a04c562e839cf06e64e987`. The TeX was inspected locally and is not needed as a runtime input.

## Exact control that ran

`scripts/offshell11/p05_four_charge_control.py` constructs all 16 monomials in two `theta` and two `bar theta` variables, with exact symbolic coefficients in four commuting momenta. It uses the source's appendix A derivative convention `{D_alpha,Dbar_dotbeta}=-2i sigma^mu_(alpha,dotbeta) p_mu`. The corresponding four supercharges satisfy `{Q_alpha,Qbar_dotbeta}=+2i sigma^mu_(alpha,dotbeta) p_mu`, with all same-chirality anticommutators zero and all `D`-`Q` anticommutators zero. These are identities in four independent momentum variables, not one favorable evaluation.

The control contains two source-identified subsectors:

1. The chiral scalar `Phi_ijk` of table 3 and appendix C: `Dbar Phi=0`. A four-complex-component basis (`A`, two fermions, `F`) is reconstructed exactly. Its four charge matrices close on all four translations without Euler equations. Removing the highest component `F` creates eight nonzero closure cells. The earliest witness is `2 i p1 - 2 p2` in the `(Q_0,Qbar_0)` anticommutator, row 2, column 1. The eight failed cells equal **exactly** the omitted paths through `F`. This is a representative auxiliary cancellation, not a reconstruction of every one of the paper's 201|56 auxiliaries.
2. The real vector prepotential `V^i` of appendix C.3-C.4: `delta V^i` is a chiral minus antichiral gauge parameter and `W^i_alpha=-Dbar^2 D_alpha V^i/4`. The control suppresses the overall nonzero `-1/4` and gauge-parameter phase, which cannot affect these linear identities. It verifies `W` is chiral and annihilates both chiral and antichiral gauge shifts. Dropping one `Dbar` factor fails gauge invariance. A Wess-Zumino slice retaining the nine mixed/cubic/quartic theta monomials is not preserved by the unmodified charges: 12 low-component cells appear in 36 charge/basis tests. A seven-pivot chiral-plus-antichiral gauge lift cancels every one, and the field strength remains unchanged by that lift. This is an explicit gauge-compensation control in the complexified vector subsector.
3. The paper's abelian three-form tensor hierarchy in appendix C.1-C.2c: for one pair of internal indices, the `u_i` gauge shift of `V_ij` cancels the `u_i` shift of `Sigma_i` in `W_alpha,ij=-Dbar^2 D_alpha V_ij/4+2 partial_[i Sigma_alpha,j]`. Four complete 16-by-16 polynomial operator checks pass with two independent internal momenta. Reversing the `Sigma` coupling sign produces 164 nonzero matrix cells. Chiral `Lambda_ij` shifts and the curled chiral `Upsilon_i` shift also vanish in `W`. This is a paper-specific cross-prepotential gauge cancellation, not the full eleven-dimensional supersymmetry closure calculation.
4. The paper's gravitino auxiliary `lambda_i^alpha=2 Dbar_dot X_i^(alpha dot)-D^alpha T_i+2i J_i^alpha`, from (2.8a), is invariant under the **arbitrary unconstrained complex** `Omega_i` pregauge parameter. The control substitutes the three published variations in appendix C.10(a,b,d), retaining the ordered convention `Dbar^2=Dbar_dot Dbar^dot`. This order independently passes both derivative commutators printed in appendix A.4a. All four 16-by-16 polynomial variation matrices, for two spinor indices and the independent `Omega` and `barOmega` parameters, vanish. Reversing the `2i J` coupling sign leaves 164 nonzero cells. This verifies one genuine source-specific auxiliary cancellation, but not yet the separate `-1/6` `lambda_i` coefficient in the component three-form supersymmetry transformation (1.5).

The machine receipt is `four-charge-control.json`, SHA-256 `086a9ecc89e308833b1cbf60aaf681c4e2dc465002a07048e938b2117116d9c3`. All 27 named checks pass. It was executed on stonkbot using SymPy 1.12, then reproduced byte-identically on the local workstation with:

```sh
uv run --no-project --with 'sympy==1.12' python scripts/offshell11/p05_four_charge_control.py
```

This 16-by-16 symbolic control is small CPU work; it did not occupy the GPU.

## Immediate full-32 screen

The source's `376|376` generic off-shell count is balanced and entirely sensible for **four** manifest charges. If that exact finite gauge quotient were simply assigned strict closure under all **32** charges at non-null generic momentum, it would fail the P03 Clifford-size gate: each parity must be a multiple of 32,768, and `376` is not. A full-32 strict extension preserving those 376 bosonic and 376 fermionic classes as independent classes would need **at least 32,392 new effective classes of each parity**, or 64,784 total. This is a conditional count for that extension architecture, not a refutation of the published four-charge construction and not a universal 11D no-go theorem. It is a cheap reason not to promote this successful P05 control into a small P06 full-32 family by label alone.

## Boundary

This does **not** reproduce the paper's complete 376|376 component laws, its 11D gauge transformations, the 201|56 auxiliary inventory, or the 11D action. The tested subsectors distinguish off-shell auxiliary completion, discarded-auxiliary failure and compensating gauge transformations. The `lambda_i` composite check is a paper-specific auxiliary invariant, but P05 still needs the separate `-1/6` component three-form coupling or a similarly direct physical-field closure witness before the whole packet can be accepted. No result here promotes a four-charge system to strict 32-charge closure or validates a proposed full auxiliary family.
