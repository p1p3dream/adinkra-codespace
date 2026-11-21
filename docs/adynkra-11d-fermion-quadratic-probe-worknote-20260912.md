# Fermion quadratic closure worknote

Exploratory, September 12, 2026. Not a sealed theorem certificate.

The first fermion quadratic homotopy prototype passes all coefficient
checks on the GPU. It uses all528 symmetric charge directions, not three
samples. The complete1024-word Clifford matrix basis is orthogonal;
all528 symmetric rank-one spinor monomials satisfy the pinned Fierz
expansion entry by entry.

Let S_T be the ordered lower-index Clifford word, with T of size1,2,5,
and b_T=xi^T C S_T^{-1} xi. Then

    xi xi^T C = (1/32) sum_T b_T S_T,
    w = sum_a p_a b_{a}.

In rotated fermion coordinates the coefficient of b_T p_a in A1 squared
has a common Clifford word S_(T xor a). Thus the first homotopy has the
form sum_T b_T H_T S_T. The prototype explicitly verifies

    d_F,1 H_0 = w Pi_2 - q_GF,0 q_FG,0 - q_WF,0 q_FW,0.

Pi_2, not the ambient identity, is essential at this bottom stage.
The target of H_0 is im Pi_3, checked by its scalar column sums.

Counts from the initial ordinary run:
-1048576 Clifford-basis Gram entries;
-540672 Fierz reconstruction entries;
-17569200 homotopy coefficients;
-29040 target-image checks;
-no detected discrepancy or overflow.

The run has not yet undergone memcheck, synccheck, or sealed payload
replay. It is not included in the76-suite certificate index.

## Next implementation

Extend through the ten fermion source levels, including the terminal
condition. Stream charge batches while retaining all528 directions.
Use two exact bounded-integer FP64 matrix products for the two A1-square
paths. For the Weyl path, covariance is not needed to reduce the projector:
the previously proved q_WF P_W=q_WF removes the intervening FW projector.
The remaining Clifford signs are characters of the form masks, turning
the55-term contraction into a matrix product.

At source levels0 and1 the translation multiplies Pi_2 and Pi_3;
at all later levels it multiplies the ambient identity. Subtract H_(i-1)d_i
before lifting. Its source projection can be removed only after proving
H_(i-1) factors through the previous minimal-source projector.
Use the already certified A90 and B165 inverse polynomials for the first
two constant lifts, then the ordinary Koszul contraction divided by i+3.
Every final coefficient must still be checked, including the terminal
level. Arithmetic and denominator operations remain checked on the GPU.

This completes neither the fermion chain nor off-shell irreducibility.
