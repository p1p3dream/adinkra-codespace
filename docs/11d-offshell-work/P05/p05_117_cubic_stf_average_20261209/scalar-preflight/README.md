# Conditional homogeneous sextic scalar join

No physical scalar evaluation was launched. The sealed rational grid is 489 nonnull directions in signed orthogonal SQPGATE1 coordinates q=(1,−2,+2,−2,+2,−2,+2,−2,+2): 9 singles, 4 per unordered pair, 4 per unordered triple. See grid.tsv for exact order and signed squares. A result file is headerless TSV with fields `node v0 v1 v2 v3 v4 v5 v6 v7 v8 q value_mod65521`. The checker rejects duplicate or off-grid nodes, wrong squares, missing entries and malformed residues. The values here must be **homogeneous sextic** coefficients in the unscaled transverse vector; do not divide the individual probes by their local radius or reuse a scalar normalization fixed only on the original sphere.

For A_i=p(e_i) let C_ij be the coefficient of t_i⁴t_j². From pair probes at v=e_i±s e_j, s=2 or 3, obtain
$$
 B_s={\tfrac12(p(e_i+s e_j)+p(e_i-s e_j))-A_i-s^6 A_j\over s^2}
 = C_{ij}+s^2 C_{ji}.
$$
Thus C_ji=(B₃−B₂)/5 and C_ij=B₂−4C_ji. For a triple i<j<k, average the four signs of e_i±e_j±e_k and subtract its three A and six C contributions; this gives D_ijk, the coefficient of t_i²t_j²t_k². The signed inverse-metric mean at squared radius −2 is
$$
 {-8\over 9\cdot11\cdot13}
 \left[15\sum_i {A_i\over q_i^3}
 +3\sum_{i\ne j}{C_{ij}\over q_i^2q_j}
 +\sum_{i<j<k}{D_{ijk}\over q_iq_jq_k}\right].
$$
These factors are the respective counts of metric pairings for monomial types 6, 4+2 and 2+2+2. Other patterns have zero mean. The exact modular checker tests all 3003 degree-six monomials, including sign cancellations. A planted mixture rejects absolute metric, omitted pairs, omitted triples and frozen signs; radial q³ gives −8. If the licensed conditional values are supplied, the join emits a₃ and the scalar reciprocal coefficient 2a₃+837 for the fixed lower Gram continuation.

## Exact left trace in the normalized exponential

Let (u=qxy), with the geometric up sign already included in the actual block operators. In the raw exterior convention the canonical ordered mixed theta generator decomposes into
$$
 L=\tfrac12\sum_p S_p\xi_p,\qquad
 R=\tfrac12\sum_p D_p\eta_p,
$$
where S and D are the active left and right Clifford labels and
$$
 \xi_p=\sum_i A_{pi}(x h_i\partial_{r,15-i}+y\theta_{r,i}),\qquad
 \eta_p=\sum_i A_{pi}(-x h_i\partial_{r,15-i}+y\theta_{r,i}).
$$
This follows by inserting the archived active wedge/derivative expressions, with the up sign spent in rewriting radical-before-active into canonical active-before-radical order. H is the signed reversal form. The established signed AᵀH=HA and A²=qI give AHAᵀ=qH. The raw exterior CAR show {ξ,η}=0 and {ξ_p,ξ_r}=2u H_pr: the displaced signs of x cancel the ξ/η mixed anticommutator. Since the active S and D anticommute with one another and with all radical odd operators, [L,R]=0 on the full exterior module.

Simultaneously orthogonally diagonalize the symmetric involution H on the two label slots; the paired sum Σ S_p ξ_p is unchanged. Its sixteen elementary products commute, each square is −u, and no nonempty product has left trace: even products are nonzero pure exterior grades, odd products in the tensor realization carry left Π and are still of nonzero complementary grade. The all-sixteen product is ordinary-traceless volume, not a scalar. Thus
$$
 \operatorname{tr}_{L,\mathrm{norm}}e^{tL}
 =\cosh(t\sqrt{-u}/2)^{16} I_{\mathrm{right}},
 \qquad t={\operatorname{atanh}\sqrt{-u}\over\sqrt{-u}} .
$$
This proof uses ordinary trace, not supertrace, and extends formally to u=0 without adjoining a numerical square root. Half-angle gives
$$
 \cosh(t\sqrt{-u}/2)^{16}
 =\big[(1+(1+u)^{-1/2})/2\big]^8 .
$$
Hence the right-only ordered word of theta length l has prefactor
`(1+u)^−2[(1+(1+u)^−1/2)/2]^8 t^l`, with 1/l! still applied to the ordered right-word expansion. The first (lambda and left trace) two factors expand as 1−4u+(41/4)u²−(85/4)u³. Use t=1−u/3+u²/5−u³/7 through this order. This is a formal identity of the chart coefficient operators, not a claim that arbitrary changes in the source and detector preserve the right-only computation.

Rebuild with rustc --edition=2021 -O join.rs -o join; ./join for checks, ./join --grid for the node file, and ./join VALUES_TSV for the conditional aggregate.
