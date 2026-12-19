# Count five forces extra cohomology in the Cartan ideal

**Status: resolved by exact ranks.** The [count-five certificate](p05_full32_cartan_count5_cohomology-20261203.md) gives ranks 15 and 6, hence one Cartan H³ line and no H⁴ in this sector. The connecting map identifies that line with one extra ideal equation class. The Euler argument below is an independent bound; its proposed rank-seven shortcut is no longer needed.

At nonzero null momentum the ordinary field has radical count three and its first-normal equation has count five. In count three the [degree-one minor](p05_full32_cartan_ghost_one_minor-20261203.md) and [degree-two minor](p05_full32_cartan_boundary_minor-20261203.md) make the physical lift unique as a cohomology class. The same need not be true of the equations or gauge parameters.

At count five take the same left active Clifford multiplicity and Spin(9) singlets as in the [compact character calculation](p05_full32_cartan_compact_panel-20261203.md). For ghost number j, sum over radical lambda degree r, replacing the spectator exterior power 3-r by 5-r. For the coefficient character one may use boost loss min(r,j-r), because boost reversal is an element of the B5 Weyl group leaving the compact torus coordinates fixed. The [checker](../../../scripts/offshell11/p05_full32_cartan_count_five_euler.py) gives the following dimensions:

| Ghost | Contributions by radical lambda degree | Total |
|---|---|---:|
| 0 | 1 | 1 |
| 1 | 4,4 | 8 |
| 2 | 7,11,4 | 22 |
| 3 | 5,10,6,1 | 22 |
| 4 | 1,3,2,0,0 | 6 |
| 5 | 0,0,0,0,0,0 | 0 |

There is no incoming degree minus one and the outgoing degree five vanishes. The Euler characteristic from zero through four is -1. Writing h for these Cartan cohomology dimensions gives **h1 + h3 = 1 + h0 + h2 + h4**. In particular at least one odd class is unavoidable, irrespective of any pending matrix rank. Nothing about degrees above five is required.

In the gravitational complex A, H1 vanishes at this momentum by the [component comparison and exact outer gauge stages](p05_full32_pure_spinor_full_first_normal_transport-20261203.md). Its H3 is the ordinary simple at count three, absent at count five. Thus, in the long exact sequence for I → A → B, H1(B) injects into H2(I), and H3(B) injects into H4(I) with zero image in H4(A). These injections are in the specified count-five compact sector. Restoring the active simple, there is at least one extra 256-dimensional copy in the gauge-parameter or equation cohomology (possibly both). This rules out a quasi-isomorphism by inclusion of the unmodified ideal with the ordinary full complex. It does not contradict uniqueness of the physical field lift, demonstrate additional propagating fields, or establish a direct summand.

A rank-seven minor of d1 in this sector would force rank d2 at most 15, hence h3 at least one since d3 has rank at most six. Without that or another rank certificate the Euler argument does not choose between the two degrees. [Exact count receipt](p05_full32_cartan_count_five_euler-20261203.json).
