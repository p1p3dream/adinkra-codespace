# Global first-momentum three-form comparison with a modified candidate

## Exact identity

Over Q, in the fixed physical Clifford convention, let U_rec be the typed
candidate in the comparison contract: multiply exactly the six curvature
coefficients by four, leaving the five torsion coefficients unchanged.
Then, for the first-momentum three-form component of the constructed map,

    Phi_A^(1) = U_rec(F) + k Lambda(F) + an element of I,
    F = dA,  k=lambda partial_theta.

This uses local polynomials only, without inverse momentum or inverse
pure-spinor coordinates. It does not verify the unchanged printed formula.

The device-produced coordinate witness is

    1327104 (Phi_F-U_rec) = k(sum_j x_j G_j) + sum_j y_j I_j,

with the nine quotient gauge tensors in selected-column order 1 through 9,
and the eleven ideal tensors in selected target-column order 0 through 10:

    x = [-416,-48,-184,38/3,-8/3,0,0,-2/3,0],
    y = [0,0,-512,512,-256,0,-768,0,0,0,0].

Thus Lambda=sum x_j G_j /1327104. The graph and pivot payloads specify the
tensors, not merely their dimensions. rational_witness.json is a decode-only
rendering of GPU-generated fractions.

## Global and rational, not a pure-spinor point fit

All terms are equivariant members of the complete 32-dimensional ambient
four-form target. Its nonzero integer-coefficient minor and exact character
upper bound make its 32 measurements injective over Q. The nine gauge
images and eleven ideal tensors give a 32-by-20 coefficient system.
Coefficient and augmented ranks are both 18 over three primes. The same
pivot pattern produces the rational witness above.

The denominator-cleared residual numerator has certified magnitude below
2^34. The three distinct primes 65521,65519,65497 are each above 2^15 and
coprime to every denominator, so their product exceeds twice that bound.
All 96 row-prime residuals vanish, proving exact equality over Q. Injectivity
then proves the polynomial identity on the entire target, not just those
measurements. All 160 further/reused diagnostic measurements agree, including
128 beyond the independence rows. A changed actual right-side entry is
detected. All raw-arrow and support checks in the producer also pass.

Four modes agree with payload
05125d9a3362007805cfcffd7a68a92291b63a6b7155e89ca6313758581847cc.
Normal execution 0.353098s, replay 0.333610s.

## Why this covers the full potential first jet

The earlier inventory notes left a possible 1485-dimensional hook-complement
witness open. It is unnecessary for this specific constructed map: the map
itself factors exactly through dA, before passing to gauge equivalence.
This supersedes that earlier open obligation, without changing the notes.

The existing three-path expression for 1728 Phi_B^(1) has two paths whose
input dependence is solely through FB. The third path ends in C=2d3 and
uses only its vector-ghost rows, since the ghost FB arrow has zero two-form
columns. The new raw-arrow audit establishes:

1. All 20444160 three-form FB entries factor through antisymmetrization of
   the derivative and potential indices. This includes 5575680 entries
   with a repeated derivative index, all zero. There are 464640 nonzero
   FB coefficients, so the comparison is not vacuous.
2. All 958320 vector-ghost/three-form entries of the raw bosonic homotopy
   HB are zero. Therefore the relevant C rows are zero on three-form input.

Both first paths depend only on F and the third vanishes on this input.
Consequently Phi_A^(1) annihilates the hook kernel identically. The section
F -> V tensor Exterior^3(V) used by the global solve was one quarter of the
signed four derivative choices, and antisymmetrization composed with this
section is identity. The section-defined Phi_F is therefore the unique
factor of Phi_A^(1). The displayed global witness composes with dA to cover
all 1815 independent potential/derivative channels. No additional hook
homotopy is needed: its actual representative is zero.

Independent raw-input mutations give one FB failure and one HB failure.
All four modes agree with factorization payload
9404e6d79ff71b876d2e1e75889551355211ebf754b51bc2d1380e3bad07d72c.
Normal execution 0.301167s, replay 0.340957s.

## Boundaries

This is a first-momentum identity for a precisely specified modified
candidate. The source recurrence/ancillary normalization discrepancy and
full field-phase/coaction join remain separate. It is not a new nonlinear
interaction, an off-shell formulation, or an irreducibility theorem.
