# Constructive target tensor basis

The ambient degree lambda^3 theta^4 target has dimension 45. Its pure-
spinor-ideal part has dimension 19, leaving a 26-dimensional quotient.
Use covariant graph contractions of

 (lambda C Gamma_[r0] lambda)
 (lambda C Gamma_[r1] theta)
 (theta C Gamma_[r2] theta)
 (theta C Gamma_[r3] psi_mu),

with r0 in {1,2,5}, r1 in 0..5, r2 in {0,3,4}, and r3 in 0..11.
Keep rank-1 lambda bilinears first to select an ideal-adapted basis.
A 45-by-45 nonzero coefficient-evaluation minor, checked with both inverse
products, would prove independence over characteristic zero. The separate
character upper bound would then prove completeness. Require the entire
sampled matrix remainder to vanish after the 45 pivots as a further guard.

For each lambda triple, sum over distinct choices of the lambda entering
the lambda-theta bilinear. The remaining symmetric pair has weight 1 on
the diagonal and 2 off it. The theta-theta bilinear contributes a factor 2.
Keep the transpose sign of antisymmetric C Gamma matrices when a mixed
lambda/theta pair is looked up in a sorted spinor-pair catalog.

Unlike the first gauge-basis probe, export exact signed i64 coefficient
sums as well as their finite-field residues. Graph parallel-edge factors
are guarded by 100000. At most 3*12*54*32^3*3^5 contributions can occur per
sample; each has absolute value at most 4*100000. The conservative total
is below 6.3e15, so all partial sums fit i64. Signed atomic addition is
implemented through its unsigned two's-complement representation. No
floating-point fitting or CPU coefficient arithmetic is used.

This constructs a polynomial tensor space. It does not yet compute the
gauge differential, solve the source comparison, or prove irreducibility.
