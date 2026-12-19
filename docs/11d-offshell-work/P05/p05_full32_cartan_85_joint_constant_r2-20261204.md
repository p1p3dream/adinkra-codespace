# Constant r=2 source construction stops at the first separating root

**Result.** The checked 37-row system remains unchanged at exact rank **28 before and after augmentation**, with 97 affine directions. The new count-seven, radical-lambda-degree-one source construction reached the basis cap before completing its first separating-root cut. No degree-two target row was added and no missing source entry was filled with zero.

## Literal support and affordable preflight

The constant count-five, radical-lambda-degree-two target has 32 ideal coordinates. The residual quadratic operator reads the degree-one, two and three equation bidegrees in its constant term and degrees two through four in its pole term. Combining those shifts with \(d_0,d_1\) and the coefficient graph gives exactly the required source envelope used for this continuation: 34 count-five columns, the 12 saved count-seven degree-two columns, 28 count-seven degree-one columns, and both pole tails. The other 49 IDs are structural zeros. The saved degree-two bank hash is unchanged. The target preflight counted 1,840 ambient weight coordinates, of which 1,834 survive the first Cartan trace filter; no target basis solve or contraction took place.

The missing source is count seven, radical lambda degree one. The exact character gives gravitational dimension 51 and Cartan dimension 18, hence ideal dimension 33. The literal contraction kernel has dimension 28, so the eventual contraction rank target is five on the ideal, not the rank of the old degree-two bank.

## Measured source blocker

Trace-first filtering reduced the new raw weight chart from 16,886 to 15,703 coordinates. The 135,708 literal sparse stabilizer equations have 592,278 entries. The modular stabilizer nullity was 94. Rational reconstruction over 65521 produced 94 exact vectors checked against all literal stabilizer equations. This is the stabilizer space, not the global ideal basis.

The root-reduction solve then reached **14,997,325** charged source-basis operations in the first separating-root cut (root ID 4, entering dimension 94). Its next update required 17,424 against the unchanged 15,000,000 cap, so the update was not executed. No separating-root block or new input bank was sealed. The target-basis and equation-contraction streams both remain at zero. The driver retains the preflight, exact stabilizer counts and measured stop separately from the old literal rows; it does not treat the 94 stabilizer vectors as global columns. The independent audit checks the unchanged 37-row common substitution and all 97 affine directions.

The next missing map is the exact **61 independent root restrictions** on this new 94-coordinate stabilizer space, followed by the rank-five coefficient contraction on the resulting 33-coordinate ideal. The stopping path repeatedly updated dense evaluated columns. A reasonable alternative is to keep the 94 columns fixed, record independent transposed root rows in that coordinate space, eliminate only the compact row matrix, and expand the 33-column kernel once. That is a proposed route, not a measured speedup or a second launch. The 32 target rows remain unread. No 85 decision follows from this source cap.

[Measured checkpoint](p05_full32_cartan_85_joint_constant_r2-20261204.json) · [Exact carry audit](p05_full32_cartan_85_joint_constant_r2_audit-20261204.json) · [Bounded checker](../../../scripts/offshell11/p05_full32_cartan_85_joint_constant_r2.py).
