# Site 9: verified lower-column inputs

At retained site [1,18,222,64495], order -2 and modulus 65521, the old210 and old120 receipts both give zero. The archived raw-one entry is zero. Separately, the Rust source checks found empty vacuum support for each of the eight active predecessors. Neither receipt used a terminal scalar read. This is a structural check on this site, not a recomputation of zeros in the unrelated off-panel raw5 bank.

The join preserved the nine completed rows. Site 9 now has seven independent lower-response constraints out of thirteen, up from five. Its ambiguity vector still pairs to 6813 with the desired response. The explicit Hodge120 request is bound to this state. Its signed stencil represents old210 + 52899 Hodge120; only after subtracting authenticated old210 and multiplying by 39405 modulo 65521 does it give Hodge120. A request is not an observed scalar.

The independent-test raw5 coverage manifest remains unchanged: 2614 covered masks of 4368, with 1754 unqualified. Of the covered masks, 2565 have no nonzero row recorded by the archived completed cursor; these zeros were not independently recomputed. Neither this bank nor the target witness certifies the rank of column fourteen.

Planning only: conditional-plan.json records the remaining response modulo the span that would result if columns 5, 3, 9 and 12 were all audited. Its ranks 8 through 11 are not reported measurements.

The accepted Hodge120 operand read was 36136 on 17908 signed keys. Multiplication by 39405 gives 36708 modulo 65521, also obtained by the independent pure literal audit (5-audit.json). The next join digest is a44d9cbe3225efca32ec9b9ddbb54c2a1491ffea3a551cd8aeb8aa76f3915ab5, local constraint rank eight.

The accepted contraction120 is 5095 mod 65521 after subtracting 10500 times authenticated Hodge120 from plus2. The nine-constraint join is feb13892eef898616743aa858d160b1de11a132de319185abe29dded3f7e7c0b. This is still nine completed retained rows.

### Accepted column 9 and fresh-basis column 12

The column 9 archive spelling D5-210-CC was admitted as assembly column 9, D5 210 double contraction, for the pinned ticket hash only. The guard checks the assembly binding, canonical unit vector, signed lower-term subtraction against the existing column 5 ticket, and audit. No historical artifact changed. The existing read gives 62122; admission produced basis 370d0ec87152b3fec62273e4d16d3c44801d15b1cb46a475623c798254b12e25.

On precisely that basis the column 12 request used a simultaneous kernel witness with column 12 coordinate 1 and target pairing 63102. The signed mixed response was 32981. Subtracting 5300 times the authenticated column 5 value 36708 gives 12430 modulo 65521, in agreement with the independent pure literal audit. This raises the local constraint rank to 11. Neither completed unit was replayed to verify or admit it.

The accepted join is after-column12.json. The independently constructed modular substitution is residual-identity.json: the pre-pivot site 9 response is 60779 + 13180 e8 + 42037 e11 modulo 65521, where e8 and e11 denote the two unit responses. The known 60779 includes raw 23915. The next pivot has diagonal 49112. Its subtraction cannot be determined until the residual response is known. The remaining task is not a pure column 2 request. Source qualification is not a terminal measurement.

### Mixed reader qualification and next site

The archived control results 31513, 58027, and 3411 satisfy
(13180*31513+42037*58027) mod 65521 = 3411. All 110 checkpoint chunks matched the literal branches at each of ten stages; wrong-center and wrong-denominator controls differed. See minus-qualification.json. The site 9 parent has 2387 keys. The unarmed release reader dry run (minus-reader-dry-run.json) recorded zero target square stages, zero native visits and zero writes.

The mixed-sufficiency.json witness pairs to 13180 with the remaining response and to zero with all accepted site 9 rows. Thus one direct measurement of the stated combination would be enough to determine the pivot subtraction without either separate pure value. The control value 3411 cannot be substituted at site 9.

In site10-affine-preflight.json, the input is W minus the unknown site 9 pivot multiplier times P9. Site 10's raw value is 11204. The three known archive equations have rank 3; their six signed split stencils are not six known scalar results. This preflight is not a site 10 fit.
