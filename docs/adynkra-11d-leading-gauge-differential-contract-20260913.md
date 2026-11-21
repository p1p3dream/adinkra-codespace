# Actual finite leading gauge differential

Use the sealed complete 22-dimensional gauge and 45-dimensional target
ambient bases. Their ideal subspaces have dimensions 3 and 19 respectively.
For every target coefficient row lambda_a lambda_b lambda_c theta_I,
compute k=lambda^alpha partial_theta^alpha by removing each distinct lambda
index x from the triple and inserting x into the sorted four-theta tuple.
A repeated theta gives zero; otherwise the sign is (-1)^position(x).
There is no extra lambda multiplicity: this is multiplication, not a lambda
derivative. The underlying gauge coefficients already include symmetric
pair multiplicities. All 1024 target measurement rows are replayed.

The target inverse minor converts the 45 pivot measurements into ambient
coordinates modulo 65521. Independently replay all 1024 rows, require the
three gauge-ideal columns to descend into the target ideal, and extract the
26-by-19 quotient block. Export its RREF, pivot choices, and kernel. Check
all kernel products and detect a deliberately changed coefficient. Expect
rank 14 and nullity 5 from the separately bound degree-7 resolution.
A nonzero rank-14 witness proves the characteristic-zero lower bound because
the integral target minor is invertible modulo this prime. The separate
resolution argument supplies the characteristic-zero upper bound. Modular
kernel vectors alone are not exported as rational global identities.

The producer also exports exact integer target and differentiated gauge
coefficients on the 45 pivot rows for a later rational comparison. Raw graph
accumulation uses signed i64 represented by unsigned atomic addition.
At most 540*32^3*81 terms, each bounded by 8*5760, contribute to any gauge
coefficient. This conservative absolute bound is below 6.7e13, safely below
i64. Three signed terms form each differentiated coefficient. A 2e15 runtime
guard is additional defense, not the mathematical overflow justification.

GPU handles graph arithmetic, differentiation, rank and kernel checks.
CPU handles compilation, I/O, orchestration and hashes. No published-source
comparison, momentum extension, off-shell closure or irreducibility is
claimed by this differential certificate.
