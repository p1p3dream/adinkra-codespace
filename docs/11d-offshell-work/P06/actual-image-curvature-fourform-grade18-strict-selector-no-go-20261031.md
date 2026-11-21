# Grade 18 four-form selector diagnostic, not a no-go theorem

**Later scoped replacement:** [the complete ambient grade 18 selector obstruction](actual-image-curvature-fourform-grade18-complete-ambient-selector-obstruction-20261031.md) resolves the previously open geometric three-space. The historical correction-space tests below remain rejected; use the replacement's full triple-factor raw-weight rows.

October 31, 2026. **Supersession notice:** the earlier version of this note incorrectly claimed a complete grade 18 selector obstruction. A later complete ambient (N=1) row calculation now excludes both hook lines (K_3,K_4), but the geometric (K_0,K_1,K_2) span remains open. See [the scoped hook proof](actual-image-curvature-fourform-grade18-hook-first-selector-obstruction-20261031.md). The raw source and geometric target calculations below remain valid; their earlier correction-space exclusion was incomplete.

The strict regular old four-form source family has eight homogeneous grade 18 channels. Its full-row two-constraint matrix has rank three in both branches and five kernel lines K0 through K4. The generic-nonnull constrained image has rank three. The common regular null input is A′=w1∧B, B=v2∧v3∧v4, p(s)=v1+s w1, with i_p A′=B/2 and P_G A′=p∧B/2. The tested action is graded right radical Q, then T, then left Fhat.

The q4 hook K4 has a valid h0 obstruction because no negative-height correction exists. The q3 hook K3 has a nonzero h2 target; its earlier first-two-factor N1 exclusion was invalid, but the replacement complete ambient N1 row excludes it. Independently, the geometric subspace K0,K1,K2 has these exact h4 target rows:

| literal Fock input → output | radial input | K0, K1, K2 target row |
|---|---:|---|
| 54817 → 26898 | 33 | (-12148899840, -94206689280, 58279034880) |
| 5864 → 27070 | 232 | (13073448960, 83501383680, -48603709440) |
| 5737 → 5739 | 105 | (-38060605440, -222670356480, 126411816960) |

The determinant is 225237541231804872432549888000. The target is a Spin9 highest type768 component: B has doubled weight (2,2,2,0), the transported radical charge has (1,1,1,1), and four raising checks pass on each factor. The selected source, right Q, and Fhat actions are equivariant.

An earlier four-copy calculation in physical84/44⊗Λ³16 reported two first-two-factor correction lines and zero Fhat rows on radial inputs 33, 232 and 105. **Those Fhat zero rows are also withdrawn:** the split `(active<<8)|radial` tensor states were inserted directly into the archived unit-Fock projector without the sealed Spin rotor. A corrected formal-r14 canary produces nonzero Fhat entries on previously zero rows. The calculation does not certify Cσ membership or correction-image exclusion. It also does not classify all total-type768 corrections. The reduced regular module has an additional Spin9-transforming 256-dimensional dual spectator. Other irreps in the first two factors can couple with that spectator to produce total type768. Therefore the three-row minor cannot yet exclude all h3 corrections or prove that K0,K1,K2 fail the selector.

The geometric three-row rank does not exclude combinations containing K3; its possible h2 correction must be resolved first. The next gate is an exact character and source-basis calculation for (44⊕84)⊗Λ³16⊗S_rad* with the charged dual action, followed by complete Cσ and Fhat correction-image tests. A fixed-spectator reduction would need its own proof before replacing that calculation. No mixed-grade, image-only, off-shell or universal conclusion is asserted.

## Reproducible records

- Eight-channel source rank: `actual-image-curvature-fourform-grade18-full-eight-stream-rank.json` SHA 7fe043d29ef143804fb565c49ec34fa79702018190b8beadaabcec7a5d3efe1c; independent audit SHA 4e08cf04e574d4be293a707373fc7988fb31132399351c8d832d1affd46ee0ee.
- Four-copy first-two-factor correction kernel: `actual-image-curvature-fourform-grade18-h3-n3-full-correction-kernel.json` SHA 9e9b7536ed7ed6995276ef53054c5ce335daa25e9ac73647a722f63b35befc9a; independent audit SHA b09de6f19f8063c31b7d1c75458a2925c714e755ec31d477335e7357c0fe99de.
- Demoted three-row producer: `actual-image-curvature-fourform-grade18-geometric-h4-correction-free-rank.json` SHA 5ccd7dd2a15c260b7c45fbe7d8a013f40a7efd469b27e5f8b826f75d735e1e1c; independent row replay SHA bf11cf8a9ba53cd3fe07ea716dbf9651ab87bee83e8cd07fc6067d2e5e6858b1. The latter certifies the row arithmetic and four tested lines only, not complete triple-factor correction coverage.
