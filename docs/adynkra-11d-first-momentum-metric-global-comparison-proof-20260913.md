# Global rational metric source comparison at first momentum

The explicit GPU witness establishes the polynomial identity over Q

    Phi_h^(1) = (G1-G2)/24 + k Lambda_h + pure-spinor ideal,
    Lambda_h = (1/1728) sum_(j=0..18) x_j G_j.

G1 and G2 are the fixed Clifford tensor formulas in the printed-metric
contract. G_j are gauge basis pivot columns 3 through 21. The exact
coefficients x are

    141/8, -1419/416, 933/416, 9/32, 3/16, 9/16, -1/2,
    19/104, -55/416, -1/2, 27/64, -15/64, 0, 0,
    -1/160, -1/32, 0, 0, -1/64.

For the denominator-cleared left side 1728 Phi_h^(1)-72G1+72G2,
the ideal coefficients in target pivot columns 0 through 16 are

    0, 0, -36, 12, -12, 18, -18, -18, 6, 0, 0, 0, 18, 12, -6, 6, 0.

The decode-only rational_witness.json copies these device-generated
numerators and denominators, with no host coefficient arithmetic.

## Why this is global and rational

All tensors belong to the complete 49-dimensional ambient equivariant
metric target space. Its independence minor was independently reproduced
using a separately enumerated exterior partition table. Therefore equality
on its 49 basis-defining coefficient measurements implies equality of the
full polynomial tensors, provided these measurements agree over Q.

The 49-by-36 coefficient and augmented matrices both have rank 31 over
three solve primes, with identical pivot patterns. A fixed zero-free-variable
solution is reconstructed rationally and checked against those primes.
The GPU bounds the absolute denominator-cleared row residuals by a
111-bit bound. It then verifies all 49 rows at eight distinct primes:
65521, 65519, 65497, 65479, 65449, 65447, 65437, 65423.
Each exceeds 2^15, so their product exceeds 2^120, more than twice the
residual bound. All 392 residuals vanish, establishing equality over Q.

All 177 evaluation rows, including 128 additional measurements, also agree
modulo 65521. Mutating a right-side matrix entry is detected by recomputing
its residual against the recovered witness. This is a matrix-input control,
not a full broken-physical-arrow replay. No inverse momentum or inverse
pure-spinor coordinate appears in the witness.

## Raw paths and validation

The left side is independently computed from the three finite-source
bosonic paths and direct Clifford formulas for G1,G2, without substituting
a pure-spinor point. The raw maps have 16988400 arrow-entry checks plus
28621824 first-momentum field-map checks. The coefficient accumulation,
rank, reconstruction, prime selection and residual verification are GPU
integer calculations. Host work is compilation, orchestration, hashing,
input/output and decoding stored fields.

Memory checking, synchronization checking, ordinary execution and replay
all pass with identical payload
91610b60a3fcff58efbae1fe6769f06aba8bf22757dc7bffdb5bfc77936e44c9.
Ordinary wall time 0.375785s, replay 0.375203s.

## Exact scope

This closes the global metric first-momentum gauge comparison for the
specified (G1-G2)/24 candidate. Its interpretation as the printed metric
term retains the explicit typed-shorthand source convention. This does
not settle every fermion/three-form source phase, the full published source
comparison, higher supersymmetry coherence, nonlinear off-shell closure,
or scalar-U irreducibility. It is a local polynomial gauge-equivalence
witness, not a new Einstein equation or a new interaction.
