# Strict fourform 330: fixed degree-ten scalar source has no regular first lift

## Scoped result

For the displayed 42-term Spin(9)-invariant degree-ten source with $L_{330}$ scalar coordinate $j=1$ normalized to 1, the projected $P_{320}D$ equation has no regular first momentum lift. This statement concerns this source only. It does not exclude other degree-ten scalar sources.

## Exact obstruction

The [primitive source receipt](../results/direct_splitting_fourform330_d1_20261031/theta10_42term_primitive_integer.json), SHA `c4f4f77ce730572c8d6a019bc88d629c2fa6eab1e42d0ed1527e352e29941239`, gives integer scale 658,944,000, gcd 1, maximum absolute coefficient 291,480 and coefficient absolute sum 1,740,202. Its complete invariant zero-momentum symbol is zero by the [650-column exact matrix](../results/direct_splitting_fourform330_d1_20261031/theta10_full_symbol_rank.json), SHA `2d62c07897018a36d67659289961ffde0528835a454a4d935adef03b20d6a16c`.

The first momentum defect lies in $j=0,1,2,3$ of the degree-eleven target. All degree-twelve corrections that can reach these grades have radical degree $k=0,\ldots,4$. The [complete joint matrix](../results/direct_splitting_fourform330_d1_20261031/theta12_j0123_42term_joint_36_84p_84n_126.json), SHA `d3913049fc5309d2ef9b576276732a4ff6026a859d06d6e093aedea57ff9433d`, includes all 249 correction channels on 392 real rows encoding 196 complex invariant target coordinates. Its exact rank is 185; adjoining the fixed defect raises the rank to 186. A 54-row rational functional vanishes on all 249 columns and evaluates the defect to $-12{,}372{,}052/1{,}164{,}371$. The [independent matrix audit](../results/direct_splitting_fourform330_d1_20261031/theta12_j0123_42term_joint_independent_audit.json), SHA `4f296e9c6d87d3a58de1ba41862a54c344527c2269f9f4ba6ec91e0409ce08c9`, reconstructs the matrix, ranks, separator, defect and complete $k=4$ character count $22+32+32+43=129$.

The external-form/Hodge and spinor transport in a nonconsecutive $k=4$, $84_n$ source was checked by [direct physical forward transport](../results/direct_splitting_fourform330_d1_20261031/theta12_direct_k4_84n_copy0_j3_16.json), SHA `ded1cadc09a2d2ff6fd65d224ba5c81d8c778fa802b7e27a64dccc6072f0eb84`, and its [independent replay](../results/direct_splitting_fourform330_d1_20261031/theta12_k4_84n_copy0_physical_independent_audit.json), SHA `05537870980551b33a8ef50e4c5527a8a171493bd0234c7bc4a2ae95a99e9ccf`. All 1,566,784 source records and all 116 $j=3$ paired coordinates agree with the adjoint ABI. A separate [$k=4$, 126 copy-11 control](../results/direct_splitting_fourform330_d1_20261031/theta12_direct_k4_126_copy11_j3_128.json), SHA `5a56475d3b5235113a3920a387e9a7160395abc4825829ca508c752a4947703f`, agrees on all 68 paired coordinates.

Since momentum preserves radical grade and $d_0$ maps correction grade $k$ only to $j=k$ or $k-1$, omitted $k\ge5$ correction channels cannot change this necessary $j=0,\ldots,3$ obstruction. Spin(9) averaging rules out a noninvariant correction to the invariant defect as well.

## Boundary

This excludes a regular/local first lift of this fixed source, not all degree-ten scalar sources. It makes no claim about strict $C_\sigma$ membership, intrinsic $\widehat F$ scalar lattice, higher leading degrees, nonregular momentum dependence or a physical quotient.
