# Complete leading gauge differential

The producer constructs k=lambda partial_theta from the fixed 22-dimensional
ambient gauge basis into the 45-dimensional ambient target basis. It does
not choose a differential merely to match a desired rank. Removing each
distinct lambda index and reinserting it into the theta tuple computes the
left exterior derivative with its exact sign.

The 45 target pivot measurements determine ambient coordinates modulo
65521. Those coordinates reproduce all 22528 entries on 1024 target
coefficient measurements and all 22 gauge columns. The three ideal gauge
columns map into the target ideal. The quotient is an explicit 26-by-19
matrix with rank 14 and nullity 5. Its exported RREF, pivot columns, pivot
rows and nonzero pivot product 50171 give an independently reproducible
rank witness. All 130 products with its five kernel vectors vanish; a
one-entry mutation is detected. The kernel vectors here are residues,
not rational homotopy witnesses.

The integral ambient target minor is nonzero modulo this prime, so rational
ambient coordinates have denominators invertible modulo the prime. Thus
the rank-14 modular witness gives a characteristic-zero lower bound. The
separately bound degree-7 resolution gives an upper bound 19-(6-1)=14:
there is no earlier homology at this total degree, and the sole surviving
homology occurs in F4. Together these establish rank 14 over Q, subject to
the stated resolution and equivariance premises of the bound proof.

Version 1 passed memory checking and gave the same numerical payload, but
synchronization checking found a divergent barrier. A thread could begin
the next skipped-pivot iteration while another read the shared pivot.
Version 2 copies the decision to a register and synchronizes before taking
the branch. All four stages now pass: memory 32.959906s, synchronization
0.772367s, normal 0.607701s, replay 0.605643s. Payload SHA256:
ed29a0471fb24c9d08e25af37ec2c78394d52453f641a36018957f9dccf8dd20.
The failed version is preserved and bound, not silently replaced.

Exact integer differentiated-gauge and target-minor coefficients are also
exported for the next rational solve. This certificate does not yet identify
a source normalization or gauge homotopy. It does not prove irreducibility.
