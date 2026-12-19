# Second excited spinor 45760: exact source roster and middle sheet

The B5 highest weight is (7,3,1,1,1)/2. Weyl's formula gives 45760, and B5→D5 interlacing yields both signs of the last coordinate in each row below, all with multiplicity one.

| Dimension per sign | Doubled D5 weight |
|---:|---|
| 144 | (3,1,1,1,±1) |
| 560 | (3,3,1,1,±1) |
| 720 | (5,1,1,1,±1) |
| 3696 | (5,3,1,1,±1) |
| 2640 | (7,1,1,1,±1) |
| 15120 | (7,3,1,1,±1) |

The Rust signed Weyl alternant computes the integer character of the exterior creator grades times the two selected geometric 560 halves. The fixed native physical graph uses the abstract odd single-creator sheet. Low grades j=0,2,4,6 have 2,14,34,50 directions, respectively; the full middle has 56. The source half ranks are 100 low plus 28 middle, total **128**. The complementary high grades are not independent descent columns. Reciprocal dimensions are checked per D5 branch and geometry, with the last source weight sign switched, not just in total.

## The actual fixed-sheet middle

The argument is the same operator identity as in the first-excited spinor sheet audit, not a numerical guess from 56/2. The square-root deck fixes the split scalar c (c²=−1) while negating the trait parameter t. The actual raw sign multiplies count d by (−1)^d and sends the c-creator and dual to their negatives at −c. In the original creator chart this swaps j and 16−j. On the second-excited source the normalizer still reverses the p-perpendicular normal axis, swapping the two signed D5 source weights. With the t⁻³/² reference, the input sign A on boost μ is (−1)^(μ−3/2), of square one. The extreme mark has μ=−7/2, hence A=−1 as before, and its odd d=1,3 negative count entries need no extra half factor.

At j8, the center phase from the eight creators is one, so the total center equals the geometric center for this grade. The actual normal reflection in S satisfies S Z S=Z⁻¹=−Z on the spinorial target. The source operator A acts on the domain and cannot introduce an additional commutator with target Z. For P_e=(1+e cZ)/2, J(F)=S F A therefore obeys J P_e=P_(-e) J. It exchanges the two 28-dimensional halves even at j8. On the chosen g0 half, x ↦ (x+Jx)/2 is an isomorphism onto the positive deck middle, with inverse 2P_g0. This is the literal middle complement after the fixed characteristic-zero split choice; it does not require an extra Hodge eigensolve or treating c as a real scalar. On other grades project center before creators.

Replay `rustc --edition 2021 -O -C overflow-checks=yes count.rs -o count`, then compare stdout to roster.log. No marked atlas or physical read was used.
