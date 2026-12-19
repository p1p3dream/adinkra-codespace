# A theta-five-divisible global polynomial correction on the frozen block

A single exact combination of the six tested (Theta(v)D_9) columns matches the entire archived 21-row block. Its exact rank and augmented rank are both five. Signed transport recovers the earlier 1,146 rows with (	heta^5), and the same correction vanishes by construction on the entire fixed-(a,v), M-free no-(	heta^5) sector. In particular it matches the previous inequivalent 1,092-row zero-source orbit without a separate fit.

## Which quotients are valid

At (a=e_{16}+ie_{18}), (v=e_{20}), set (eta=	heta^{16}+i	heta^{18}). The signed momentum wedge is (M_k=-etawedge), and (Theta(v)=	heta^5). The evaluated Koszul differential is (q_0=iota_a), with (q_0eta=q_0Theta(v)=0). Thus the ideals ((eta)) and ((eta,Theta(v))) are stable under (q_0). The quotient by ((eta)) removes just one line, not both active variables. Deleting (	heta^{16},	heta^{18}) separately reads the coefficients with neither index present, which is legitimate for this M-free row projection. It is not a chain quotient: (q_0	heta^{16}=1) and (q_0	heta^{18}=i).

On the full polynomial cone before evaluation, take (C_{10}=Theta(v)D_9) with (D_9) independent of (v), lambda degree three and theta degree nine. Its (q_0)-image is
[
 (v^TClambda)D_9-Theta(v)q_0D_9.
]
The first term vanishes at the specified (a,v), and only there is this argument for the (	heta^5) support imposed. These are genuine global cochains, not lifts that require inverting a spinor coordinate. The full (d_k C_{10}) starts at theta nine, so the earlier theta-seven rows remain fixed. The theta-eleven companion is not tested here.

The projection to such factors can be defined before cone reduction. Let (s_j=C e_j), so (Theta(s_j)=	heta^j), and set
[
 P_Theta C(v)=rac{Theta(v)}{23}sum_j iota_j C(s_j).
]
Since (sum_jiota_j(	heta^j D_9)=(32-9)D_9), this is an equivariant idempotent onto the factored subspace. It preserves the representation filter and does not differentiate any lambda ideal. The other two test columns use (K h_{2k}widetildePhi_0(y)) for (D_9), where (K=	heta^TC	heta/2), (h_{2k}=partial_{lambda,Gamma_{2k}	heta}), and (y=4eta_{m met}) or (4Pi_T). The tilde is the literal upstairs polynomial, so the lambda derivative is taken before passing to the quotient. Clifford covariance and the verified full Lorentz intertwiners of (widetildePhi_0) give genuine global vector/symmetric-tensor constructions. In the projected (L_y) cases the differentiated factor is (ig(-2K h_{2k}+K^2sum_jiota_jpartial_{lambda,Gamma_{2k}C e_j}ig)widetildePhi_0(y)/23). The Clifford direction is (2e_j) for radical (j) and zero for active (j) in these trace terms.

## Allowed types and ambient widths

Multiplication by the invariant spectator pairing (Theta) is an injective equivariant map of polynomial tensor spaces: a theta-nine form killed by wedging every theta coordinate is zero. Hence the compact-scalar boost-(+2) joint-cubic filter is the same for (D_9) as for its factored (C_{10}) image. The candidate shapes remain ((1),(2,1),(3),(3,2)). The Weyl calculation on the no-spectator module (Gamma_3otimesLambda^9 S) and its internal-degree-12 Koszul tail gives:

| Shape | (D_9) domain | (q_0) kernel | (q_0) image before projecting rows |
|---|---:|---:|---:|
| ((1)) | 5 | 2 | 3 |
| ((2,1)) | 47 | 14 | 33 |
| ((3)) | 20 | 8 | 12 |
| ((3,2)) | 101 | 34 | 67 |
| Total | **173** | **58** | **115** |

The internal-degree-12 Tor is at ((lambda,	heta)=(5,7)), not at or before this tail. The kernel subtraction through lambda degree three is therefore exact. The 115 is a pre-projection (q_0D_9) width, not a lower bound on the evaluated (Theta(v)q_0D_9) rank. We did not enumerate that image.

## Shared exact fit and coverage

Column order is (P_Theta C_{22}, C_{013}, Theta K h_{2k}widetildePhi_0(4eta_{m met}), P_Theta L_{4eta}, Theta K h_{2k}widetildePhi_0(4Pi_T), P_Theta L_{4Pi_T}). The first column has zero read on this frozen block. The (C_{013}) column is already factored and agrees with its archived exact read. Prioritizing the saved pivot rows, solve for one Gaussian coefficient vector and substitute it in all 21 rows:
[
 left(0, -rac{138179581861}{29803878720000}, -rac{823}{73248}, rac{13823}{167424}, rac{2346824229}{29435929600}, -rac{8150812427}{88307788800}ight).
]
Independent substitution verifies the prior 364-row slice and the seven original rows using their signed transport. A size-five read minor on rows ((0,4,12,18,19)) is (-344484478976i/3615384375). The signed subgroup then gives 1146 distinct previously covered rows containing (	heta^5), now matched by the factored fit.

There are (inom{15}{6}inom{14}{3}=1{,}821{,}820) six-radical M-free rows without (	heta^5) at the same (a,v). All match identically by the structural support, for **1,822,966** known matches counting the disjoint transported support rows. The remaining 1,091,946 M-free rows containing (	heta^5) are not decided by this certificate. No alternate spinor point, row on the excluded momentum support, source production, earlier top computation, or higher companion was checked. The sparse calculation used 219,465,768 cofactor multiply-add contributions and completed in 4.02 seconds.

[Exact receipt](p05_full32_metric_c10_theta_factor-20261203.json) · [Substitution audit](p05_full32_metric_c10_theta_factor-20261203-audit.json) · [Checker](../../../scripts/offshell11/p05_full32_metric_c10_theta_factor.py).
