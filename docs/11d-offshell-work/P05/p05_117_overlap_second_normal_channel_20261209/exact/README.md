# Exact rational second normal scalar

The source is a scaled BigInt clone of the sealed 81-node scalar
producer (original.rs). The exact cubature is performed by
mean_exact.rs. It does not rerun the modular producer. Archive
pilot and remaining logs are used only as modular comparison
values; all 243 node/order reductions are checked.

## Integer bookkeeping

Only native seed orders 0,1,2 are needed. All retained seed
coefficients are multiplied by their positive global denominator
lcm, and the 44 signed detector coefficients by their own lcm.
Exact division is checked in both conversions. The active Clifford
word cloud omits the factor 2^(-l), where l is word length in
the mixed theta substitutions, and stores integer coefficients.
The lambda coefficient reader at derivative orders i,j stores
4^(i+j) times its exact rational coefficient: the spin numerator
uses the literal signed Clifford factors and the exterior generator
is multiplied by four. Binomial and signed arc coefficients
retain the original ordering, with the factorials handled by
the final scale rather than by a modular inverse.

For the n-th h-compensating term, the exact values scaled by
90 are 90, −q(180+30l), and q²(270+78l+5l(l−1)), respectively.
The common integer outer scale is
2^4·4^4·24²·90 = 212336640, divisible by each
2^l·4^(i+j)·l!·i!·j!·90 actually encountered. The runner
checks that divisibility and does not divide signed terms
with integer truncation. A node denominator combines this
scale and the two global lcms; the final rational join
reduces fractions exactly.

## Scope

The two archived comparison logs and exact 81 nodes are used to apply
the orthogonal quartic moment weights. The normalized reciprocal
coefficient is 2 times the one-sign second scalar plus 81, for
the precisely linear B_beta and the stated opposite identification.
This is a scalar obstruction for the chosen continued pairings;
it does not rule out a quadratic change of the pairings, nor
certify the full matrix or a global action. The aligned node's
third group is independently compared over Q to the signed
Wick read. The other aligned groups are compared to the
corrected independent factorized residues.
