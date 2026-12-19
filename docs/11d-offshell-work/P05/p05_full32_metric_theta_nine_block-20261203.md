# Full first-momentum source on a six-row theta-nine block

The full finite comparison gives (y_8=-73/1350) at the original theta-eight word ((0,1,2,4,6;17,20,21)) in the raw metric normalization. Hence the original prescribed theta-nine coefficient is (+73/1350). The first four rows agree with the same multiple of the old primitive, (-73/777600). The fifth row separates them exactly. Adding the independent (0+1+3) Clifford contraction below gives rank two, but the source augments it to rank three. This excludes only the span of these two primitives.

## Source computation

We use (a=e_{16}+i e_{18}), (v=e_{20}), (k=(e_0-e_1)/2) and the raw component input (y_{m met}=4sum_{j=2}^{10}e_{jj}) from the pinned Euler column. The table reads (s=-Theta(v)Phi_1(k;y_{m met})). Multiply the source column by (-1/16) if using the separately specified physical metric normalization. Neither primitive is rescaled for that convention, and it does not change any ranks.

In (Phi=epsilonsum_j(-hV)^j), the lambda-independent component differential is subtracted in (V). The scalar momentum wedge drops out since (h_{m raw}t h_{m raw}=h_{m raw}t i=0). Each surviving (Phi_1) path has one upward linear arrow and seven downward arrows, reaching (F_0) in exactly eight steps. From (F_{6B}) the only reachable upward blocks are (F_5	o F_{6B}), (F_{3B}	o F_4), and (F_2	o F_{3E}). The first two come from the same archived (Q_f) coefficients with opposite (S) signs and ordinary coefficient transposition. The third uses the archived (Q_g) Clifford formula. With raw momentum slot difference (p_0-p_1), their signed denominators are (12,-12,12), respectively: (6) from the archived six-times convention and (2) from the half-slash. The unlowered (CGamma^p) slots are checked against (H_3). Routing includes both (F_4	o F_{3B}) and (F_4	o F_{3E}) tails; there are six paths in all, including both ways of reaching the (F_2) loop. Their signs and internal Euler denominators are recorded separately in the receipt.

The checker uses the raw subset recurrence with integer Gaussian parts and divides by the signed product of cumulative internal degrees and arrow denominators. It checks the previously sealed local (y_6) normalization and four local coefficients of (q_0 y_8+M_k y_6=0). Two of the latter have nonzero summands: (326/225,-326/225) and their (i)-multiples. This is a convention check on the full first-momentum circuit, not another top-chart test.

## Six simultaneous rows

Each row lists the ordered radical and active theta indices. (c) is (q_0C_{22}) from the original (2+2) contraction; (b) is (q_0C_{013}).

| Row | Radical indices | Active indices | (s) | (c) | (b) |
|---|---|---|---:|---:|---:|
| 0 | 0,1,2,4,5,6 | 17,20,21 | (73/1350) | (-576) | (48) |
| 1 | 0,1,2,4,5,6 | 17,20,23 | (73i/1350) | (-576i) | (48i) |
| 2 | 0,1,2,4,5,6 | 19,20,21 | (73i/1350) | (-576i) | (48i) |
| 3 | 0,1,2,4,5,6 | 19,20,23 | (-73/1350) | (576) | (-48) |
| 4 | 0,1,2,5,8,12 | 17,19,20 | (-317/9450) | (-576) | (48) |
| 5 | 0,1,4,5,6,7 | 17,19,21 | (7i/200) | (0) | (-48i) |

For (C_{013}), keep the old rank-five spinor bilinear (F_I=lambda^T CGamma_{2kwedge I}lambda) and metric contraction. With (K=	heta^TC	heta/2), replace (K^4) and the two rank-two factors by
[
 K^3(v^TC	heta)
 sum_{j=0}^3(-1)^j(lambda^TCGamma^{i_j}	heta)
       ,(	heta^TCGamma^{Isetminus{i_j}}	heta/2).
]
The induced gamma-three matrix with (C) is skew. The evaluated quadratic theta factor uses its increasing-index coefficients, including the indicated (1/2). This construction uses one fixed momentum vector and invariant tensors only, so is an allowed global vector primitive. We contract its whole evaluated exterior product directly. Its (d_k)-image starts at theta nine and the sealed theta-seven rows vanish by degree.

In row order (0,4), the ((s,c)) minor is (-8832/175). In rows (0,5), the ((c,b)) minor is (27648i). In rows (0,4,5), the ((s,c,b)) minor is (423936i/175), or (58108mod 65521) at the archived choice of (i). Thus the fifth row already excludes the old primitive, and the two-column span still fails with the new one.

## Scope

All six rows annihilate the entire (M_k B_8) even with prior-kernel contributions, because neither (	heta^{16}) nor (	heta^{18}) is present. In the same projected support with (	heta^5) present there are (1{,}093{,}092) possible coordinate words, of which (1{,}093{,}086) were not tested. Words with (	heta^5) absent, words on the momentum support, other spectators and spinor points, theta-eleven companions and other charge-word conditions are outside the test. No lower primitive was set to zero for necessity. No global theta-nine obstruction or exact global preimage follows from this block.

[Receipt](p05_full32_metric_theta_nine_block-20261203.json) · [Checker](../../../scripts/offshell11/p05_full32_metric_theta_nine_block.py).
