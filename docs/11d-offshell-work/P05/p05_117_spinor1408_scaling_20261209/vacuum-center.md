# Vacuum grade-zero candidates and the center lift

At δ=1 use the [exact compact highest mask 128](../p05_117_spinor1408_vacuum_20261209/compact.json) with coefficient +1. Its doubled weight is (3,1,1,1), and the rational compact orbit check has dimension 128. Because the archived equation seed is a compact scalar in this tensor convention, (Z_0=P_0(c)(wotimes{m seed})) is a compact highest vector of that same type or zero. Here (P_0=prod_i b_i c_i) is the unit number-zero projector, with ({b_i,c_j}=delta_{ij}); no geometric center projection or degree-one normalization is included. The polarization is Spin(10)-stable. Its exterior-degree-zero factor is trivial under connected Spin(10), which has no nontrivial character. The grade-zero target therefore contains just the two geometric 560s. Each has one compact 128; the negative-extreme probe (v_*) has nonzero compact-128 projection in each corresponding source type, as proved in the [scaling note](README.md). Extend the two images via the unique corresponding Spin(10) intertwiners, taking both 144 components zero. This defines (F) with (F(v_*)=Z_0); this is a source normalization, not a claim about the ordinary normalized read.

In the original coefficient conventions the raw reflection satisfies (S(wotimes{m seed})=-wotimes{m seed}): the seed is odd in physical radical count and S fixes the active input. The radical letters change sign and the active letters do not, so every creator or normalized dual at (c) conjugates by S to its negative at (-c). Every factor (b_i c_i) therefore conjugates with positive sign. This gives (Z_0(-c)=-S Z_0(c)). At the rational fixed probe (v_*), (J F(v_*)=-S F(v_*)). Evaluation at (v_*) is injective on the selected reference Hom because its projections to the four distinct source types are nonzero, including when a target type has multiplicity. Hence constant conjugation (sigma_c) gives (sigma_c F=JF), and the half-trace (F_+=(F+JF)/2) descends over the rational scalar field; on (v_*) it is exactly the odd raw-count part.

The [first literal pole control](../p05_117_spinor1408_vacuum_20261209/pole.json) has (r=3), right mask 0, output left mask 22 and full dual radical mask 65535. Thus (d=r+16-operatorname{popcount}(m)=3), and that coefficient of (F_+(v_*)) is the order −1 pole coefficient in the chosen reference normalization. It is 43446 mod 65521. The chart entry called theta-zero is at dual mask zero and is **not** the pole: it is 22075 and provides the amplitude control. The unit vacuum top ratio is −1 there. This excludes this one candidate after faithful reduction, irrespective of the ordinary count-five class.

## The complementary center and its phase

Let (Z) be the actual Spin(10) center element with charge-label action ((r,a)mapsto(a,-r)). On Fock degree zero there is no open (j) leg. It acts on the two vacuum geometry components by (+c,-c); the same comment about a trivial exterior-power character applies on the complementary top degree. Using the [corrected center grade](../p05_117_corrected_center_baseline_20261208.md) and [archived signed center action](../p05_117_selected_physical_210_highest_20261208.md), the row-zero center chart amplitude at ((r,t,u,w)) is the ordinary vacuum chart amplitude at ((4-r,t',u',w')) multiplied by

[
 (-1)^r,(-c)^{|t|+|u|}(-1)^{|t||u|},a b d,quad
 (t',a)=U_{mathrm L,mathrm{pre}}(u),quad
 (u',b)=U_{mathrm R,mathrm{pre}}(t),quad
 (w',d)=U_{mathrm L}^{-1}(w).
]

Here (|t|) and (|u|) are populations, not integer mask parity. The predecessor maps carry the source convention of the independently reconstructed [Ward table](../p05_117_remaining_D7_source_20261209/held-out-test/reduction/ward-local/README.md); the active map has its own inverse convention. There is no factor (1/2), (c), open-label phase, or ell factor in this raw center operator. For a restored raw coefficient, multiply the center chart amplitude by the **target** unit-vacuum coefficient at the desired radical mask. Do not assume the migrated input chart has the same top ratio.

The [Rust calibration](center-check.rs) checks both right-generator identities (ZL_i=-A_i Z) and (ZA_i=L_i Z) on all masks, including inactive branches. It checks (U_w^2=1) on all active masks and (Z^2=(-1)^{|t|+|u|}) on all chart pairs and five radical lambda grades at the selected w. On this odd vacuum the square is therefore −1. The two pullbacks in [the calibration receipt](center-receipt.json) are:

| Target ((r,t,u,w)) | Migrated input | Raw center chart factor mod 65521 |
|---|---|---:|
| (3,22,0,128) | (1,255,233,127) | 33854 |
| (3,24,1,128) | (1,254,231,127) | 31667 |

The center lift is a rational group operator, while S induces the little-group reflection and (SZS=Z^{-1}=-Z) on the odd sector. Thus ((ZF)_+) is anti-invariant under (sigma_c); use (c(ZF)_+) if a rational complementary column is required. This unit rescaling changes a residue determinant, not its rank.

The [two-row physical receipt](../p05_117_spinor1408_vacuum_20261209/pair.json) gives determinant 24986 mod 65521 before that rational rescaling, and 32744 after it. If the deposited physical residues have the same good-prime model, the rank-two test excludes the entire 2-dimensional J-positive sector from the paired Fock degrees 0 and 16. The grade-zero reference Hom has dimension two (one per 560); J carries it to top degree, and (F_+) and (c(ZF)_+) span their paired J-positive space once this minor is nonzero. It leaves the other 38 reference dimensions and the full normalization question open. The calibration itself uses no seed or physical read.
