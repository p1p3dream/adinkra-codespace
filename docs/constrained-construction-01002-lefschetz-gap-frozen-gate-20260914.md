# Fixture-level Lefschetz gap test

The completed six-arrow algebra leaves P=diag(1,1,0,0,0). Before scanning further adjacent channels, join this projector to the invariant exterior Lefschetz decomposition.

Use the same literal five degree14 highest fixtures and C_(i,31-i)=c_i=(-1)^popcount(i&21). Define

    L = sum_(r=0)^15 c_r e_r wedge e_(31-r),
    Lambda = sum_(r=0)^15 c_r i_(31-r) i_r.

These are ordinary coefficient transpose adjoints and invariant under the pinned Lorentz action. The full exterior identity is [Lambda,L]=(16-degree)I. At degree14 the coefficient is 2.

The published scalar inventory has 01002 multiplicities 1,2,2,3,4,5 at degrees 4,6,8,10,12,14. Hard Lefschetz therefore gives primitive occurrences at 4,6,10,12,14, each once. Their L Lambda eigenvalues at degree14 are 40,28,10,4,0. This is an expected spectrum, not an identification of the literal fixtures.

GPU gate: form Lambda x at degree12, L Lambda x at degree14, L x at degree16, and Lambda L x at degree14. Check all coordinates of the commutator. Compute G_ij=<x_i,x_j> and A_ij=<x_i,L Lambda x_j> exactly. The previously certified G is diagonal; check that again, including all cross entries. Lorentz invariance and completeness of the five highest fixtures give the exact reduced operator T_ij=A_ij/G_ii, with numerator/denominator exported separately. No individual fixture is presumed primitive.

Check A's 2-by-3 cross block is zero, and the first two-dimensional block has trace68 and determinant1120 by cross-multiplying against G_00 G_11. These prove its spectrum is {40,28}. Completeness plus the primitive inventory then identifies the complementary spectrum {10,4,0}. Failure of this join is a bounded negative, not license to change the spectral expectation.

A literal +1 mutation in one composed output must produce a nonzero commutator residual. Inputs are bounded by32768, first compositions by16*32768 and second compositions by256*32768. Full integer operations fit signed64 by these explicit bounds. Moments use signed128 reductions, with G bounded by2^47 and A by2^55; the trace/determinant cross-products remain below2^112. No CPU scientific arithmetic. Less than32MiB of device data, four modes under the existing shared lock.

If P matches primitive degrees {4,6}|{10,12,14}, any single exterior wedge or contraction changes primitive degree only by +/-1. Consequently its source-to-source adjoint loop changes primitive degree by at most two and cannot cross this gap. This is a selection rule for the whole one-step star at this vertex, not a full supersymmetry splitting theorem. A longer path through another Lorentz vertex or momentum/source-constraint coupling is then necessary.

The no-scan conclusion applies to projection onto a COMPLETE Lorentz isotypic target channel, or a target projector proved to commute with primitive-degree decomposition. Such projection preserves primitive degree. It does not apply to an arbitrary partial target-copy projection, which can mix primitive components. Explicitly epsilon maps L^k P_d into L^k P_(d+1) plus L^(k+1) P_(d-1), and contraction has the same +/-1 primitive-degree bound.
