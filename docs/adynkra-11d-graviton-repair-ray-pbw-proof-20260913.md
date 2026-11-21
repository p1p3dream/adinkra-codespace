# Exact Clifford matrices for the eight graviton-54 ray corrections

The eight bound low-degree D5-highest vectors are mapped into exterior
degrees 20,20,24,28,20,24,22,24 using the invariant spin pairing and
volume duality. For a sorted exterior mask m, the output mask is
complement(bit_reverse(m)). The coefficient is the product of
J_(a,31-a) (-1)^(31-a) over occupied indices a, where
J_(a,31-a)=(-1)^popcount(min(a,31-a)&21) with an additional minus sign
for a>15. This follows by mapping each vector into its dual covector,
then contracting the ordered covector wedge into the volume form.

Both forward and reverse-index duality joins are checked. Every positive
D5 long-root action on each high-degree vector vanishes exactly, providing
an independent covariance check on duality signs. There are 1,031,800
duality coefficient checks and 4,858,016 high-degree highest-weight checks.

The bound theta-to-Clifford convention then reverses the mask and multiplies
by the product of the canonical metric coefficients. Packed paired
antisymmetrization and independently sequential Clifford action produce
identical matrices in every entry. The four state/index arrays use the
same basis as the prior raw graviton matrix. Each correction is a
1,330,520-cell block-rectangular matrix of Cartan weight 2e1. The original
leading graviton matrix is included unchanged as matrix zero.

There are 11,974,680 matrix comparison checks, including the leading-matrix
self-copy; 10,644,160 compare the eight independently assembled correction
matrices. Correction matrix contents are 4,16,2,1,8,4,8,4. Dividing each
correction by its positive integer content is a permitted reparameterization
of its free coefficient. Normalized maxima are
3600,900,66,2,630,85,189,340.

## Arithmetic and rejected diagnostic

Version 1 performed division by unsigned content, corrupting negative
entries. Its stage passed flags did not test reconstruction and are
explicitly rejected. The retained output is diagnostic history only.
Version 2 uses signed division and verifies coefficient times content
reconstructs every original entry, with a normalized magnitude guard.

Input exterior coefficients are bounded by 10^9. For a fixed Clifford
matrix entry there are at most binomial(16,8) paired subsets, each with
scale at most 2^16, so the absolute assembly sum is below 8.5*10^17 and
fits signed 64-bit arithmetic. The observed normalized values are much
smaller. No rejected version-1 matrix is used downstream.

All four version-2 stages pass with identical payload
210be1fef82d531652305a7138ca38c1af364878d2f5bfd793c2b63f851d619d.

This certificate gives exact matrices for the transverse highest component
of the possible corrections. It does not join the mixed-vector and scalar
source branches, solve the full 13-parameter constraint, or prove a smaller
SUSY multiplet. The next ray-level calculation tests linear combinations
and their support/rank before undertaking the remaining source joins.
