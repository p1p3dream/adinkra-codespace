# Index-3 transverse spinor (157696): source-only roster

The B5 highest weight is doubled [9,3,1,1,1]. Exact Weyl dimension is 157696. Restriction to D5 gives the six familiar weight pairs from 45760 (144, 560, 720, 3696, 2640, 15120) plus the two new pairs 7920=[9,1,1,1,±1] and 48048=[9,3,1,1,±1]. All occur once for each last-weight sign. The exact signed Weyl alternant uses the same actual odd single-creator frame and two marked geometric chirality halves. Each branch passes the reciprocal deck dimension check under (j,g,w5) ↦ (16−j,1−g,−w5).

| Grade | Complete width | Old highest only | Fresh directions | Canonical half-open ordinal slice |
|---|---:|---:|---:|---|
| 0 | 2 | 2 | 0 | [0,2) |
| 2 | 14 | 14 | 0 | [2,16) |
| 4 | 34 | 34 | 0 | [16,50) |
| 6 | 56 | 50 | 6 | [50,106) |
| 8, geometry g0 | 33 | 28 | 5 | [106,139) |

Within a grade use intended lexical ID order, not the numeric ordering of dimensions. Only exact highest-system geometry, weight, degree, creator and signed root conventions qualify old source reuse; no marked or physical value transfers from 45760. Its highest archive checksum manifest digest is 2a713a4905ce0d3e2c9db629d3fc5dc85aba321caa410d996fd502741ce60364. No fresh highest solve is asserted by this roster preflight.

At j8 the creator-center phase is one and the spinorial geometric center obeys SZS=Z⁻¹=−Z. The source deck part acts on the domain while Z acts on the output; thus J exchanges the two center projections. Choosing g0 and mapping x to (x+Jx)/2 parametrizes the actual positive-deck middle, not a Hodge sign guess. There are 106 low plus 33 middle directions.

The extreme unit mark adds one more ell to the second-excited spinor mark; its boost is −9/2, the extra contraction is +1, and the reference shifts by one power to t⁻¹/². Thus on the extreme mark the negative raw counts are still odd d=1,3 with powers d−5 and no extra half factor. This relies on the established matched ordinary normalization and does not perform an ordinary count-five read.

Compile count.rs with rustc --edition=2021 -O -C overflow-checks=yes and compare exact stdout to roster.log. No physical evaluation.
