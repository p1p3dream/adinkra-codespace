# A globally polynomial degree-six Maxwell bottom witness

19 November 2026. The first allowed frame degree really does produce the Maxwell bottom curvature. There is a global degree-six polynomial covariant on the exact null shell with values in the unchanged gamma-traceless frame at exterior degree 19. Its literal exterior-degree-16 three-form coefficient, in the pinned Cartan chart, is **\(-8073879771576008704\,i/11\)**. The coefficient can be normalized to any required bottom value. This proves endpoint availability, not a complete coupled solution.

## Construction

Identify the degree-six shell representation with its dual using the harmonic pairing. At null momentum the sixth pure power of the momentum is already traceless. Write the external module as \(R_6\otimes\Lambda^4 V\) and take the open pair \(p^\sharp=v_4^-\), \(C=v_1^+\wedge v_2^+\wedge v_3^+\wedge v_4^+\). A verified Clifford rotor sends the pair to doubled weight \(\lambda=(10,2,2,2,0)\). The donor module contains exactly one irreducible summand of this highest weight.

Build the B5 extremal projector from all 25 positive roots in a checked normal order. Normalize the lowering roots so that \([E_\alpha,F_\alpha]=\alpha^\vee\), checking the identity on the spin, vector and gamma-traceless carriers. The five raising generators agree with the literal action already used for the lower-degree Maxwell intertwiners. For weight \(\lambda\) the root factor is

\[
\sum_{k\geq 0}
\frac{(-1)^kF_\alpha^k E_\alpha^k}
{k!\prod_{j=1}^k (\langle\lambda+\rho,\alpha^\vee\rangle+j)}.
\]

A bound on each Cartan coordinate provides a finite cap on each sum. The rational donor projection has 32 nonzero coordinates, coefficient \(-95/308\) on the original rotated slot and zero for all five raising residuals. On the receiver, the same projection applied to one fixed 44-term integer seed gives 408,712 nonzero exact coordinates with common denominator 26,611,200. All five rational raising residuals vanish.

Map the projected donor highest vector to the projected receiver highest vector, extend equivariantly on the single matching donor summand and set the map to zero on the other summands. This defines the polynomial map without a denominator in momentum. Undoing the rotation and applying the frozen three-form operator gives the bottom coefficient stated above. The open-parabolic orbit and covariance extend the single anchor equality to the whole exact shell. The only possible visible bottom four-form direction at the anchor is the fixed transverse three-form wedged with momentum, so normalization of the displayed face also normalizes the bottom curvature.

## Literal and GPU checks

The 56 possible endpoint coefficients were recomputed over the Gaussian rationals from the literal bank, with all route signs checked via the three required Clifford contractions. The independent check matches both embeddings modulo 257 and one modulo 241. The 4090 projects the full 44-term seed in the same sparse representation and matches **every** reduced coordinate of the rational vector. The resulting bottom residues are 237 and 20 modulo 257, and 128 modulo 241. The 257 projection also matches an independent compiled CPU evaluator byte for byte. Device memory and synchronization checks report zero errors.

The preceding degree-27 normalized witness can be adjusted at the bottom using this frame term without changing the top or the bands already verified through degree 27. The reason is support, not cancellation: \(H_{19}\) has highest three-form exterior degree 22, highest first derivative exterior degree 23, and highest metric exterior degree 20. It can change the unverified lower coupled rows and the low metric bands. The degree-25 obstruction in the earlier 71-input truncation still stands as a statement about that truncation. The full physical lift must satisfy the intervening descendant and Rarita equations and the metric selector simultaneously. No off-shell gauge arrow or decisive 77-column result follows.

[Exact projection, endpoint and device replay](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-Maxwell-degree-six-global-bottom-20261119/).
