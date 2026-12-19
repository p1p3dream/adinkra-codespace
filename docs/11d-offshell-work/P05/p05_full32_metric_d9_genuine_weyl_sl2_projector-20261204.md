# One diagonal Chevalley string leaves a nonzero Weyl S1 coefficient

The test reconstructs all 61 raw packets and checks their product against all 285240 saved raw S1 entries. It does not project an arbitrary signed-fold representative. Only the selected simple root is projected. Among the four simple roots that fix the actual curvature polarization in both directions, index 1 has the cheapest one-step slot price (34436). Its normalized root is ((0,2,-2,0,0)).

The literal spin operators obey ([E,F]=H), ([H,E]=2E) and ([H,F]=-2F) with unit scale on both (E) and (F) for this root. The right action is on the cubic spin and spectator slots; the exterior covector uses the negative transpose. Both actions leave the 30-entry curvature factor untouched. The left and right weights each lie in ([-8,8]), so the total lies in ([-16,16]) and (E^k) vanishes on weight zero for (k>8). All denominators (k!(k+1)!) in the projector are units modulo 65521.

## Factored evaluation

Use
[
 P_0=sum_k(-1)^k F^kE^k/(k!(k+1)!)
]
in the two raw packet factors via divided powers. The price before scattering was **1326** nonzero products and **363483** spin-only Cartesian terms, versus **10904490** terms if the curvature factor were expanded. Actual nonzero (E)-order stops at 5. The final spin support has **106760** terms; the 30-entry curvature factor remains factored. Both selected root actions kill this projected vector exactly. Total counted work was **2099234** moves.

An independent single-site transpose verifies the nonzero full coefficient **46523 modulo 65521** at exterior mask **8298496**, right key **(21,23,23,16,1)**. Only orders 2 and 3 contribute to this coordinate, with values 55050 and 56994. This audit uses the original raw coefficient archive and the actual transposed root steps, not another full projector run.

The archived genuine 42200 row-100 control (**33165**, native norm 32948) remains nonzero under the same projection and is killed by both selected root actions. Its genuine invariant evaluation is preserved since the difference from the original control is a sum of root-generator images. No physical control was recontracted.

**Scope:** S1 survives this one diagonal (mathfrak{sl}_2). This is not a full Lorentz invariant witness, global exclusion, or genuine correction pivot. The 101 prefix and all 400 selected crosses are unchanged. No root sweep or incidence closure was run.

[Factored projector receipt](p05_full32_metric_d9_genuine_weyl_sl2_projector-20261204.json) · [Independent coefficient audit](p05_full32_metric_d9_genuine_weyl_sl2_projector_audit-20261204.json).
