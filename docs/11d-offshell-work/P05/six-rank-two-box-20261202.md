# One rank-two matrix meets both tensor detector caps

On the pinned pure-time, fixed-return family, the answer to the bounded c=0 question is **yes**: a single positive semidefinite Hermitian H33 of rank two gives both 14-dimensional tensor detectors rank nine. This is an existence certificate over the real algebraic numbers (using complex coordinates), not a claim that the matrix entries are Gaussian rationals. It is not a factorization of either whole tensor block or of the complement.

## Construction

Use the literal inverse baseline S^-1, the three Kraus maps K0,K1,K2, and the verified swap from the [exact two-detector reduction](p05_doublet_carrier_spin4_complement_rank2_h33-20261202.md). Lift a complex 12-by-2 matrix into the visible form slots as (A,B,C,A), with the two columns supported on the plus eigenspace and the four invisible coordinates set to zero. Call the lifted matrix U and set H33=UU†. Both detector ranks then agree. Put V=[K0 U,K1 U,K2 U] and M=diag(4,4,2,2,4,4). It suffices to solve the single Hermitian equation

    M^-1 - V† S^-1 V = z z†,    z in C^6, z nonzero.

The certificate uses 60 real variables, ordered as the real then imaginary parts of the 12-by-2 coefficient array (row major), then the real and imaginary parts of z. The 36 equations are the diagonal, then the real and imaginary parts of the strict upper triangle. A numerical search selected the chart only. The existence proof does not assume that the numerical center solves the equations.

## Rational certificate

The [data](six-rank-two-box-20261202.json) fix 24 coordinates at rational values and supply a rational center, 36 free indices, and a rational 36-by-36 preconditioner B. The [standalone checker](../../../scripts/offshell11/p05_six_rank_two_box.py) directly rebuilds the real quadratics F from the pinned rational Kraus maps and inverse baseline. It verifies the opposite detector's row swap and the lift's input-swap symmetry. With radius r=10^-20 in the maximum norm on the free variables, it verifies using integer and rational arithmetic:

* The center step ||B F(x0)|| is less than 5 times 10^-56.
* The derivative bound ||I-B DF(x0)|| + r ||B|| ||D²F|| is less than 1.1 times 10^-9. The Hessian norm bound is a maximum absolute sum over both free derivative indices for each equation.

Therefore x -> x-BF(x) is a strict contraction mapping the closed box into itself. The preconditioner is invertible since ||I-B DF(x0)||<1. Its unique fixed point solves F=0. At least one real component of z stays nonzero throughout the box, so the Schur core is positive of rank exactly one. Fixed coordinates and polynomials are rational, and the real root is isolated on this slice.

Schur congruence with the nonsingular 14-dimensional baseline and 6-dimensional middle form now gives each detector inertia (4 positive, 5 negative, 5 zero). If U had rank less than two the update would have rank at most three, inconsistent with the five-dimensional detector nullspace. Thus H33 has exactly the required rank two. The actual-cap spectator allocation file has 1,728 c=0 allocations with tensor positive multiplicities both four and p33 at least two. This last check concerns signature availability, not existence of a complement map.

## Next test

The two rank-nine principal detectors exhaust the c=0 capacity for their respective tensor types. In a full rank-nine extension, every additional cross column must annihilate the detector radical. Check this condition on the same H33 and the same remaining variables. The singlet, vector, remaining tensor rows and chiral blocks, auxiliary translation, momentum dependence, and off-shell closure have not been established by this certificate.


## Cross-column result: neither pinned detector witness extends

The independent [mixed-sign witness](p05_doublet_carrier_spin4_complement_rank2_witness-20261202.md) also hits both detector caps, with inertia (7,2,5) rather than (4,5,5). Its rational verifier reproduces the saved receipt. But both visible solutions fail one further necessary condition, even with the two allowed chiral blocks unrestricted.

On columns 14 through 27 of the adapted (1,3) block, adjoining rows 28 and 29 to the detector introduces entries independent of both chiral blocks. The [cross-box checker](../../../scripts/offshell11/p05_six_rank_two_cross_boxes.py) uses the saved literal transfer to select a 10-by-10 minor for each witness. Every transfer coefficient affecting the minor either belongs to a forbidden zero block or depends solely on the visible 16-by-16 part of H33. This is stronger than failure for a particular zero extension on its other four directions.

Let M0 be the rational minor at the box center. For each minor the checker builds a rational preconditioner B and bounds the variation of UJU† across the entire original witness box. In the matrix infinity norm with scalar bound |Re|+|Im| it verifies ||I-B M0|| + ||B|| sup ||M-M0|| < 1/1000. Hence the minor remains nonsingular at the certified root. One tensor block has rank at least ten, exceeding the c=0 cap of nine. This eliminates the two visible witnesses, not the positive or mixed signatures, the swap-even family, or rank two generally. Subsequent searches must impose the cross-column conditions together with the detector equations.


The [independent PSD audit](p05_doublet_carrier_spin4_complement_psd_cross_audit-20261202.md) checks all 2,160 center derivative entries and finds a rank-ten minor in each tensor for the zero invisible extension. For a different visible H33, the two forced cross rows need not be treated as independent searches. On the full affine family their raw transfer coefficients obey B_right(H) R = B_left(tau H tau†), where R is the detector row swap and tau exchanges copy slots A and D. The [coefficient check](../../../scripts/offshell11/p05_six_cross_swap.py) compares the constant terms and every nonzero transfer coefficient without assuming H is Hermitian or rank two. Therefore for any H commuting with tau, the second set of forced cross equations follows from the first. The first set must still be solved jointly with the detector square.
