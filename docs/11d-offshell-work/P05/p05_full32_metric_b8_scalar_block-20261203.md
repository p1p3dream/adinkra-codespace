# Complete Lorentz-scalar B8 image on the metric top chart

The complete Lorentz-scalar \(B_8\) block has top rank **7** and diagonal rank **2**. Adding the six saved Fierz-family columns before imposing diagonal cancellation gives ranks **9** and **4**. Its diagonal-preserving image is five-dimensional and does **not** contain the corrected residual. These are characteristic-zero results on the sealed 42-coordinate chart. They do not test the remaining genuine \(B_8\) isotypes or the shared \(A_6/Y_5\) freedom.

## Complete domain and literal column construction

Factor the invariants as
\[
  \operatorname{Hom}_{\operatorname{Spin}(11)}
    ((\Lambda^8S)^*,\Gamma_3\otimes S),\qquad
  [\Gamma_3]=[\operatorname{Sym}^3 S]-[V\otimes S].
\]
The common highest weights are in undoubled orthogonal coordinates. The two middle columns are the exterior and polynomial-plus-spectator multiplicities.

| Highest weight | Exterior | Polynomial + spectator | Product |
|:--|--:|--:|--:|
| (2,2,2,2,2) | 1 | 1 | 1 |
| (2,2,2,1,1) | 1 | 1 | 1 |
| (2,2,1,1,1) | 2 | 2 | 4 |
| (2,2,1,0,0) | 1 | 1 | 1 |
| (2,2,0,0,0) | 1 | 1 | 1 |
| (2,1,1,1,1) | 2 | 1 | 2 |
| (1,1,1,1,0) | 1 | 1 | 1 |
| (1,1,1,0,0) | 1 | 1 | 1 |

The total is 12, matching the independent Weyl-character count. In the normalized frame the doubled Cartan generators are \(\Gamma_0\Gamma_1,-i\Gamma_3\Gamma_9,-i\Gamma_4\Gamma_6,-i\Gamma_5\Gamma_7,-i\Gamma_8\Gamma_{10}\); each root operator is selected from the corresponding weight part of a literal two-gamma generator. The two first-coordinate-one types cannot contribute to the right input of doubled boost +4 (three active lambdas and an active spectator). Their top columns are identically zero.

The exterior highest solves use exterior masks with insertion signs. On the polynomial side symmetric tensors are paired with cubic monomials by multinomial normalization. Trace on their symmetric slots is the dual of multiplication by a defining quadric, so the trace-free dual implements the quotient rather than just choosing unrestricted cubics. On the extreme slice the eleven forms restrict to the one active quadric; the lower-boost witness uses all eleven. The right-side evaluation of \(a^3\otimes v\) is projected by a Spin(9)-invariant pairing induced from \(C\Gamma_0=1\), pairing opposite transverse weights at fixed boost. The block Gram includes both copies when a highest weight has multiplicity two. Identical Levi lowering words carry the resulting coefficients to the exterior basis; its literal chart read applies \(\bigwedge^8 C\) to the evaluation arguments \(a\wedge W_7\). Thus \(q_0\) inserts \(a\) before all seven ordered test arguments with no extra factorial. The chart and the corrected residual are the saved ones, and no angular data are used.

The computation is over \(\mathbb F_{65521}\), \(i\mapsto24297\). Its highest nullities agree with the characteristic-zero Weyl counts, and the solving minors are units. Consequently the normalized highest bases lift over the localization of \(\mathbb Z[i]\) at this prime. Levi lowering spans the indicated irreducible slices by the certified dimensions; all the pivots and pairing inverses used there are units. The ten nontrivial columns are therefore reductions of genuine global columns, not lifts assumed from the active quadric alone.

## Exact upper bounds and membership

The [global Koszul computation](p05_full32_nonminimal_metric_filtration_characters-20261203.md) gives scalar \(q_0\)-image dimension 8 before taking the top. One dimension is lost: the certified \((1,1,1,1,0)\) match is invisible in the top, but is not in \(\ker q_0\). At the same \(a=e_{16}+i e_{18}\), its lower-boost literal \(q_0\) coefficient has residue **583**, with raw spectator 0 and seven adapted theta arguments \((8,10,13,14,15,16,18)\). Hence the characteristic-zero scalar top rank is at most 7. The chart seven-minor attains it.

For the diagonal upper bound, substitution \(v=\lambda\) is globally equivariant and commutes with the theta contraction \(q_0\). The scalar diagonal top therefore factors through the scalar \(q_0\) image from \(\Gamma_4\otimes\Lambda^8 S\) without a spectator. At internal degree 12 the [resolution](../../adynkra-11d-source-pairing-degree-gate-20260913.md) has no homology at exterior degrees 8 and higher. Using \([\Gamma_4]=[\operatorname{Sym}^4 S]-[V\otimes\operatorname{Sym}^2 S]+[V]+[\Lambda^2 V]\), the scalar source-tail counts at lambda degrees 0 through 4 are \((1,1,0,2,4)\), giving upper bound 2 by the alternating sum. The chart diagonal minor attains it.

Let \(C_s\) be the ten scalar chart columns and \(M\) adjoin the [six finite-family columns](p05_full32_metric_b8_fierz_family-20261203.md). The trace-seed half of that family is already scalar. The symmetric-traceless half contributes at most two new columns by its exact upstairs Fierz relation. Thus \(\operatorname{rank}M\le9\), \(\operatorname{rank}JM\le4\). Here \(J\) is the first seven chart rows and \(Jr=0\) for the corrected residual \(r\).

| Matrix | Certified rank | Selected determinant mod 65521 |
|:--|--:|--:|
| \(C_s\) | 7 | 12802 |
| \(JC_s\) | 2 | 65440 |
| \(M\) | 9 | 11526 |
| \(JM\) | 4 | 33389 |
| \([M\mid r]\) | 10 | 58067 |
| \(M(\ker JM)\) | 5 | 32198 |
| \([M(\ker JM)\mid r]\) | 6 | 25757 |

In particular, the ten-minor on rows \((0,7,6,8,10,11,15,1,3,12)\) and columns \((0,1,2,3,4,5,6,13,14,r)\) already rules out the full joined span in characteristic zero. The last two minors check the diagonal-preserving calculation in the residue field. The equal upper and lower bounds for \(JM\) make its kernel lift on its pivot chart. No constraint was imposed on the diagonal of an individual column.

## Cost and replay

The \((2,2,0,0,0)\) pilot used highest slices of sizes 2940 and 40, with ranks 2939 and 39, Levi dimension 44, and 29 lazy exterior descendants. It retained 38,544 sparse entries, did 114,712 moves and gave ten nonzero chart coordinates in 1.75 s (125,927,424 bytes peak RSS). For the remaining blocks a depth-first descent held only the active path. Their largest retained path contained 59,092 entries; the full top run with the saved pilot took 40.83 s (182,353,920 bytes peak RSS). The independent lower-boost witness took 2.46 s (198,279,168 bytes peak RSS). No dense ambient tensor was formed.

The [receipt](p05_full32_metric_b8_scalar_block-20261203.json) includes the literal matrices, all selected minor coordinates, normalized highest-solve hashes and the lower-boost witness. Run `p05_full32_metric_b8_scalar_block.py --workdir <fresh-directory>` for the pilot, add `--pilot <pilot-json>` for the top, or use `--invisible` for the independent lower read. The three JSON outputs are inputs to `p05_full32_metric_b8_scalar_seal.py`, which recomputes the small minors and character bounds.
