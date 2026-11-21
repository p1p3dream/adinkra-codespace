# Grade 16 four-form selector obstruction

**Status:** scoped negative theorem for the homogeneous grade-16 strict regular-G4 constrained family, on the saved regular Morita source lattice. This is not a cross-grade or universal off-shell result.

The complete homogeneous strict regular-G4 source family has 13 typed channels.
At normalized nonnull momentum, both constrained-source branches have rank 3 and
kernel dimension 10. Write its saved integer kernel basis as K0 through K9.
All tests below use the same regular four-form parameter
A' = w1 wedge v2 wedge v3 wedge v4, with p(s) = v1 + s w1 and
i_p A' = (v2 wedge v3 wedge v4)/2.

At height 1, only the two q4 20010 channels contribute. Two target rows have
determinant -125252075520000, while both complete ambient N0 type-768
correction lines have zero Fhat on those rows. Therefore K7 = K8 = 0.

At height 3, the q3 20100 copies and q5 20100 copy contribute. Their common
integer source scale is 1024: the q5 column must be multiplied by 16 relative
to its raw forward-rotor payload. Three exact target rows, including the
distinguishing input 46241 to output 45673, have determinant
-65901355687173466305331200000 on K5, K6, K9. The complete height-2
correction alternatives are N2 and s times N0. Full raw type-768 target-weight
N2 basis scans and both N0 highest operators have zero Fhat on all three rows.
Thus K5 = K6 = K9 = 0. After these necessary gates, at most five source
directions remain, namely K0 through K4.

At height 5, three geometric target rows have rank 3 on K0 through K4,
with minor 109912892075596051944302293549056000 on K0,K1,K2. Complete
ambient correction images from N4, s times N2, and s-squared N0 vanish on
all three rows. Each N4 row was tested against all 78,436 raw type-768
target-weight columns, with nonzero unrestricted controls; a separate
unindexed first-row replay passed. The remaining necessary source span is
two-dimensional. In the plus branch its basis in K0 through K4 coordinates
is (0,-17,0,59,0) and (0,240,0,0,59). In the minus branch the second
vector is (0,-240,0,0,59).

At height 7, the two residual source vectors have a full-rank selected target
matrix. Its determinants are
7029809299570744809599533056000 in the plus branch and
6699623002957665229848182784000 in the minus branch. The complete ambient
height-6 correction consists of N6, s times N4, s-squared N2, and s-cubed N0.
All 335,372 raw type-768 target-weight N6 columns vanish on each selected
row, with nonzero unrestricted tensor controls. The lower correction pieces
vanish on the same rows by the preceding exhaustive scans. A separate full
N6 replay independently checked both rows. Therefore no nonzero grade-16
constrained source combination satisfies this necessary physical-null
selector equation. The proof needs neither a null-DVR liftability assumption
nor C_sigma classification of the correction space, because it excludes the
entire ambient correction source at those rows.

The result is restricted to the homogeneous grade-16 strict regular-G4 source
family, common physical-84 parameter A', and the saved regular split-Morita
source lattice. It does not cover cross-grade mixing, singular/pole lifts,
changed parent laws, image-only relation descent, or the full off-shell
presentation.

Evidence:

- q4 primary `actual-image-curvature-fourform-grade16-q4-h1-selector-gate.json`
  SHA-256 `99e6dcc752f52afa78a6ecc16f3f530394377e947f0eb5ab1f14fc80c420bc5d`;
  independent SHA-256 `974f3826b384f0c1952c104d49d5571b47a772843155e0a2a5d7165a8d2fce04`.
- h3 primary `actual-image-curvature-fourform-grade16-h3-hook-necessary-rank.json`
  SHA-256 `442f0f5ccf2909d246455de54c4f2ab95092ff26a6f82c9b736f730fecfa686f`;
  independent SHA-256 `8c7d509d41c34b6af5c25f86fe5cf90726e6de60b66c7b285df891ff0061755c`.
- h3 three-row completion `actual-image-curvature-fourform-grade16-h3-complete-ambient-three-row-rank.json`
  SHA-256 `152d936164074884a2ad3f30771482117475a19d2af5a82f4cb30ecf02f2d3e0`.
  Independent replay SHA-256 `ec7aeb5b702b43b7c661cd7d49e7010e83e48dddc24767f97b771c7a297f8ad0`.
- h5 three-row reduction `actual-image-curvature-fourform-grade16-h5-complete-ambient-three-row-rank.json`
  SHA-256 `9b5101d5e9f7b586e72a07e1058b2d33aeae5ece634a8c7f0e9d3eeb831413c4`.
  Independent audit SHA-256 `a239a71fb11852ff21639e74c0e7bafa38708da859ba5244f34f554e4d6bf61a`.
- h7 selected-row producer `actual-image-curvature-fourform-grade16-h7-complete-ambient-two-row-candidate.json`
  SHA-256 `8c9502e1a0ba2f236ffadcdac2fa5c6a3842a3139a9e9fbcddca768ddb9f3b5b`.
  Independent full N6 replay SHA-256 `8a25211d325272c114adc366ed0d6e5dba2ec4651ec9be253a354dda06d5e87b`.
  Independent combined binder SHA-256 `7b6ae8f9e413e30f3a396d4a5ab62ea0a92fa7a27cf8dde5c9cccaa4f4fa3372`.
