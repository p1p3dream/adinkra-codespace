# Shared-target projector extension decision

The two20010 exports are sealed as89e45508fe12101fd6155c72f7b690ea06942cf33048b71079dbf46a92f74cbd, with rank3 for both complete degree15 target channels. The old six-arrow01002 commutant is exactly X_old=aP+b(I-P), with P=diag(1,1,0,0,0).

Let G be the new four-copy20010 source Gram, H_A and H_B the full-coordinate output Grams for11001 and30001, and C=Y_old^T Y_new the5x4 cross-Gram of the two realizations of the SAME degree15 11001 target. Verify every shared ambient mask agrees before using C. All Grams use the already established invariant highest/lowest C-pairing join, not an arbitrary multiplicity Euclidean transpose.

Use unrestricted4x4 variables X,Z and scalar variables a,b. The complete34-variable linear system has88 equations:

    G X = Z G,
    Z H_A = H_A X,
    Z H_B = H_B X,
    X_old C = C X,
    Z C^T = C^T X_old.

The last two equations are the cross-loop conditions. X_old commutes with the old source Gram. Both shared arrows have full row rank3 into the complete common target, and the new30001 arrow also has full row rank3. Therefore the self- and cross-loop conditions are equivalent to compatibility with all the declared incoming/outgoing arrows and a single common11001 target endomorphism. A nonzero common scalar in either source Clebsch pullback cancels from its associated loop equations, so no missing relative scalar normalization is being guessed.

Each whole Gram/cross-Gram may be divided by one positive common content. No row-specific or column-specific normalization is allowed. Expected ranks are4,3,3,3 for G,H_A,H_B,C. Proven inherited upper bounds and GPU modular lower bounds certify these ranks.

All Gram products are reduced on the GPU in signed128 with per-input bound2^32 and fewer than2^20 coordinates, so sums are below2^84. Primitive entries must be at most2^60. Exact identity-vector verification stays below2^66. GPU modular elimination uses prime2147483647 and signed64 products below2^62.

If the full88x34 matrix has modular rank33, the exact nonzero identity kernel vector (a=b=1, X=Z=I4) provides the matching upper bound, proving characteristic-zero nullity1. If rank is smaller, export an INCONCLUSIVE modular lower bound and do not pretend it is the exact rational nullity. A literal +1 mutation of a must give a nonzero exact full residual.

The resulting claim, if positive, is only scalar commutant for this expanded TEN-arrow exterior multiplicity diagram. It excludes extending the previous nontrivial projector through these particular added channels. It is not a full momentum-dependent constrained-supermultiplet calculation and is not an irreducibility theorem.

The exported modular pivot product is the signed elimination product, not the determinant of a specifically ordered pivot-row/pivot-column minor. Its role is to record the nonzero elimination pivots supporting the modular rank lower bound.
