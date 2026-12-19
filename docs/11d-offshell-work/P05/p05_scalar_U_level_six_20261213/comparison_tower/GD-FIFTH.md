# G+D: the two theta-five directions extend modulo m^6

This is a statement about lifting at the vertex in the [ordinary comparison](GD-ORIGIN.md), not about evaluating the target matrix at zero. Both leading scalar classes can be continued through order five. The [degree-eleven obstruction](GD-CARTAN11.md) means that freeness would require **exactly one** line at degree five at the end, not at every jet.

## The preceding quotient

To clarify the [quartic transfer](GD-QUARTIC.md), use mask 996186 **after subtracting its interpolation on the seven G pivots**. The seven rows are coordinates on im G0, by the rank-seven minor and exact upper bound. Thus the cleared functional kills im G0. Its domain is ker d4(0), since the differentiated identity puts the transfer there; no noncycle is being tested. If extended to the nine-dimensional target, declare it zero on a chosen complementary direction detected by d4(0). No vanishing on all of im G0 is claimed for the uncleared mask. The bordered determinant proves nonvanishing after clearing.

## Returning to the ideal

Write F=F0+F1+F2 for the two rows G,D (G2=0). Keep the ordered product c_i c_j, rightmost first, and doubled weights of [GD-CUBIC](GD-CUBIC.md). At order five the unknown has theta 15, with targets B4 at 14 and B3 at 13. The [Cartan proof](GD-CARTAN5.md) makes G0 onto the required cycles. Decompose Sym^5 V into harmonics H_k times (p²)^((5-k)/2).

| k | D target | D0 from returned I columns, mod 2147483647 |
|---|---:|---:|
| 1 | 5 | 5 |
| 3 | 18 | 17 |
| 5 | 11 | 11 |

The [return constructor](gd_return.rs) starts with the lowest cubic dual and independent ordered raising paths. In B3* tensor exterior² S the weight -33111 has 1477 positions. Five lowering equations give two lowest vectors, as required by [character](gd_return_check.log); [table](gd_return.tsv) records the ordered paths and pairs. Thus we have integral-at-the-prime trial maps I3* to B3* tensor exterior² S. Use the first plus seven times the second. Apply each raising path to the exterior value of a B3 covariant (the highest harmonic argument is killed by raises), then wedge the pair in increasing index order. This gives an I3 correction, invisible to G. We do not assume the trial map spans the ideal.

The [basis calculation](gd_fbasis.rs) at ghost 3 and k=1,3,5 has nullities 5,18,11 matching [character dimensions](gd_strands.log), with direct substitution on uncompressed coordinates. Unit-pivot lifting applies to these systems and the return constructor. [Probes](gd_fdec.rs) select independent coordinates on the D target and transpose D0 there. [Return transpose](gd_fret.rs) removes the pair with the sign of the intervening letters, then lowers in reverse path order with common prefixes combined. See [log](gd_fret.log). The [extra columns](gd_fplus.log) and the [joint trial rank 27](gd_fjoint.log) do not establish an upper bound.

## Filling the missing k=3 row

At k=3, G0 has rank 10 and the next arrow has rank 5 by [contraction](gd_fcart.log), [next contraction](gd_fsy.log), and the 15-dimensional middle space. Vary the order-four coefficient by p² times an H2 covariant v at theta 13. Impose F0 v=0. This changes the fifth error only at k=1,3. The k=1 error can always be solved by the first line above. At k=3 form the bordered map on v and an H3 correction u at theta 15:

    (v,u) -> (F0 v, G1 v + G0 u, D1 v + D0 u).

Here and below the upper harmonic product is taken after removing p². Use the highest vector tag 10, with c31 contributing +2 times wedge by theta_1. Contraction at letter 31 on the odd source has positive sign. Write c_i = contraction_i + b_i wedge. Then D1 uses (b_i wedge) contraction_j + contraction_i (b_j wedge). All rows use the same polynomial, not divided-power, convention.

Use the 15 previous independent probes, ten fifth G probes and all 18 fifth D probes. The v columns are eleven Cartan columns, eight I columns raised twice by Omega as at order four, and two more from applying the highest Clifford-vector derivation twice to I scalars at theta 13. This derivation acts by setting the low bit on each even letter, with zero on odd letters. It is the action by derivation of Clifford multiplication by the highest vector, hence the square applied to an invariant gives the highest harmonic square. The u columns are twenty Cartan and the eighteen returns.

[Compression](gd_transfer5.rs) finds one modular relation on the 18 returned D rows. The [border](gd_border5.rs) retains the corresponding combination, the 15 lower and ten G rows. On the 41 non-return columns these 26 rows are independent. On the return columns they vanish. Therefore the complete rank is at least 26+17=43, also in characteristic zero. This uses a unit minor, not a lift of the modular relation. The first block has exact rank 15. On its kernel the last two blocks lie in the ten-dimensional G cycle space plus the full 18-dimensional D space, by the complex identity. Hence the map there is onto. This proves the lifting assertion without freezing the fourth-order choice.

[Reverse elimination](gd_borderaudit.log) gives rank 26, falling to 25 without transfer. Sign mutations change pivot products but do not drop rank. The [CAR control](gd_fcar.log) instead expands the second term as a scalar minus reversed wedge-contraction and checks all 21 lower-column entries, the weights and the extremal equations. The [independent forward control](gd_return_control.log) checks the same universal return table on the next k=6 sector, not a second evaluation of the fifth-order matrix.

[Bank digests](gd-fifth-banks.sha256) are relative to the previous scratch directory. For the forward control use its gd6 subdirectory. The joint higher-order and nonscalar freeness tests are separate.
