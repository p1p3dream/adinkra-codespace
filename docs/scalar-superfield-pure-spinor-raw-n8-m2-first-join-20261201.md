# First \(m=2\) covariant in the fixed raw \(N=8\) chart

1 December 2026. The same raw scalar, level-16 assignment, null momentum, two source singlets, and actual pure-spinor target as the [upper-slot calculation](scalar-superfield-pure-spinor-raw-n8-physical-comparison-20261201.md). This is one new covariant and one common-input test, not a verdict on the thirteen-dimensional \(m=2\) slot.

## Certified symbol and its two products

Use the pinned gamma exterior forms, spinor pairing \(C\), and vector metric. In notation suppressing tensor indices the symbol is
\[
 (\lambda C\Gamma(p) D)\wedge
 \big\langle\lambda C\Gamma^{(2)}\lambda,\,
 D C(\iota_p\Gamma^{(3)})D\big\rangle
 \wedge (D C D)^{\wedge 3}.
\]
The bracket contracts the two exterior vector indices using the inverse vector metric. The archived coefficient convention sums sorted subsets on the contracted exterior edge. This fixes any common factorial normalization. The three \(\lambda\) slots are commuting, the nine derivative slots are exterior, and the two \(p\) insertions use the same momentum. Thus this is a polynomial Lorentz contraction before taking the null chart, with weights \((m,r)=(2,9)\). Its differential-operator action uses the Weyl quantization of the exterior derivative symbol, not ordered products in place of Weyl words.

At the separating point \(\lambda_*=e_0+e_7+e_{24}+e_{31}\) the symbol has 8,008 nonzero derivative words. Three widely separated coefficients were replayed by direct derivative partition and contraction. Each evaluated product, on \(u_{44}\) and \(u_{84}\) separately, has 27 nonzero entries among the 47 degree-three separating coordinates. This certifies that the symbol is nonzero in the pure-spinor quotient and acts nontrivially on both source lines. The [receipt](scalar-superfield-pure-spinor-raw-n8-m2-first-join-20261201.json) includes both products and both closure columns, not just their sum.

The numerical assembly enumerates the constant, one-derivative and two-derivative factors, joins them on their contracted form indices, and wedges sparse derivative masks. For the bidegree band \(b\) the contracted source row uses \(4-b\) active Weyl factors and \(5+b\) radical derivatives. Since their total degree is nine, the sign on moving one block past the other is positive. Independent explicit antisymmetrization gives 1,280 checks on representative words up to length four, including two simultaneous Clifford contractions.

## Fixed common input \(u_{44}+u_{84}\)

Let \(L\) contain the symbol products at that fixed input, \(D=\operatorname{im}d_2\) in the actual polynomial quotient, and \(C=d_3\). Use the archived 47/31 degree-three and degree-four separating coordinates. All thirteen upper-slot columns are included in both joins, including nonclosed columns. The generic upper-slot exact field is reproduced in the new degree-three coordinates and in the degree-four zero check.

| Columns | \(\operatorname{rank}[D,L]\) | \(\operatorname{rank}(CL)\) | Physical dimension |
|---|---:|---:|---:|
| Eleven \(m=3\) and two \(m=4\) | 21 | 9 | 0 |
| The same columns plus this \(m=2\) symbol | 22 | 10 | 0 |

The dimension is \(\operatorname{rank}[D,L]-12-\operatorname{rank}(CL)\) because \(D\subset\ker C\), and both coordinate maps are injective on their polynomial invariant panels. This result includes every cancellation between the new column and the previous ones at \(1:1\). The new field direction increases the rank modulo actual gauge by one, but adds one independent closure obstruction as well. This does not decide other input ratios or other \(m=2\) symbols.

For a bounded follow-up at this fixed ratio, the proven \(26\)-dimensional invariant field panel and archived rank \(13\) of \(d_3\) leave four field directions modulo the joined span and actual gauge, with three closure directions still available. Adding four independent field directions in that quotient would force a physical class. The archived two upper-slot products can now be read from the receipt without rerunning their gamma contractions.

Replay from the repository root:

    python3 scripts/offshell11/certify_quartic_pure_spinor_raw_n8_m2_join.py

No dense panel, ratio sweep, or GPU job was used.

The joined replay took 53.14 seconds on one local CPU core and peaked below 320 MB RSS. Receipt SHA-256: f741d32c4264c63813604b9248849cdc20f0c0af1d865d679e43e6573737fe20.
