# Global first-momentum metric comparison: exact witness contract

Use the complete ambient metric target basis of dimension 49, ideal basis
of dimension 17, and gauge basis of dimension 22 with its three ideal
columns first. The quotient gauge dimension is 19. All assertions below
are success criteria, not results until the corresponding runs pass.

## Actual differential

Evaluate k=lambda partial_theta on the selected 22 gauge tensors at the
49 target independence rows and 128 further target sample rows. For each
distinct lambda value in a target monomial, remove it from lambda and
insert it into the increasing theta tuple, unless it repeats a theta.
The sign is (-1)^insertion_position; no extra lambda multiplicity appears.

Only the selected rank families are evaluated. The 49-by-49 target inverse
converts these values to ambient coordinates. Verify all 177-by-22
predictions and that the three ideal gauge columns have zero quotient
image. Export the 32-by-19 quotient differential, its RREF, five kernel
columns, pivot data, exact integer evaluation minor and 128 extra rows.
Expected image rank is 14, with 160 kernel residual checks. Its rank upper
bound uses the degree-eight exact Koszul strand. The kernel residual
mutation is a residual-level control, not a replay of a broken arrow.

## Source comparison

At the same 177 target rows, independently replay the three ordered paths
of the finite bosonic source circuit, giving exact integer 1728 Phi_h^(1).
Compute G1 and G2 directly from their Clifford tensor formulas on arbitrary
lambda monomials, not by substituting a pure-spinor point. All distinct
lambda permutations and all 120 theta permutations are included. The last
theta pair therefore gets its factor two from the permutations themselves;
G2 retains the factor two for its ordered contracted vector pair.

Set R=1728 Phi_h^(1)-72 G1+72 G2. Solve the 49-by-36 system whose columns
are 19 gauge images and 17 ideal tensors, with R as its right side. Expected
coefficient and augmented ranks are both 31. Matching pivot patterns over
three solve primes define a fixed zero-free-variable solution; reconstruct
its rational coefficients. Then verify all 49 row identities over enough
independent primes that their product exceeds twice the denominator-cleared
integer residual bound. This gives an equality over Q, not just modular
agreement. Verify all 177 evaluation rows modulo 65521 independently.
Mutate an actual right-side matrix entry and rerun its residual computation
with the recovered witness. This is a matrix-input control, not a full
physical-arrow mutation test.

A successful rational identity is

    Phi_h^(1) - (G1-G2)/24
        = (1/1728) k sum_j x_j G_j + pure-spinor ideal.

All participating tensors are equivariant members of the complete
49-dimensional ambient space. Its independence minor makes the 49 exact
coefficient identities a global polynomial identity. No separate favorable
point or unproved extrapolation supplies globality. There is no inverse
momentum or inverse pure-spinor coordinate.

The interpretation of (G1-G2)/24 as the printed metric term retains the
explicit typed-shorthand phase convention in its separate contract. This
would settle the metric first-momentum gauge comparison in that convention,
not the full fermionic/three-form source join, all supersymmetry coherence,
nonlinear off-shell formulation, or scalar-U irreducibility.
