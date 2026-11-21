# An explicit trace on invariant minimal top polynomials

## Scope and result

This certificate constructs a coefficient functional on the Lorentz-INVARIANT
subspace at lambda^7 theta^9 of the minimal pure-spinor Koszul complex. It
annihilates the incoming exact invariant and is nonzero on its one-dimensional
cohomology. It is not a general-purpose trace on non-invariant input, a
non-minimal regulated integral, a coupling normalization, or irreducibility.
Its normalization has not yet been joined to Phi(e_F9) in the finite source
circuit. The existing abstract normalization remains a separate convention.

All indices below are zero-based canonical binary spinor indices. Theta
monomials are in increasing order. For an invariant polynomial f, define c1
and c2 as the ordinary polynomial coefficients of

    c1: lambda24^5 lambda31^2 theta1 theta2 theta3 theta4 theta5 theta6 theta7 theta15 theta23,
    c2: lambda24^4 lambda31^3 theta1 theta2 theta3 theta4 theta5 theta6 theta7 theta15 theta16.

Then the exported functional is

    tau(f) = -(c1(f)+c2(f))/96.

No factorial-normalized monomial convention is implicit. The two coefficients
are well-defined modulo the pure-spinor ideal: their lambda weights have
first two entries -7,-7, while no vector quadric can supply -2,-2 and its
degree5 multiplier cannot supply less than -5 on either axis.

The function above is only certified on invariant inputs. Applying this raw
two-coordinate formula to an arbitrary non-invariant polynomial is NOT an
exported Lorentz-invariant extension or a proof that it kills every exact
non-invariant polynomial. Scalar source-top normalization and fully contracted
invariant comparison tests are legitimate intended uses.

## Exact three-singlet complex

Let P=lambda24lambda31-lambda25lambda30+lambda26lambda29-lambda27lambda28.
The previous slice receipt supplies maps from Spin7 harmonic polynomials of
degrees2,3,1,1 into the incoming theta10 seed, top theta9 seed, and both other
theta9 seeds. Write the corresponding invariant slices as

    incoming E = P^2 S2,
    A = P^2 S3,
    B = P^3 S1a,
    C = P^3 S1b,
    outgoing D = 60 P^4 theta0 theta1 theta2 theta3 theta4 theta5 theta6 theta7.

Each S uses scale60 and the exact primitive theta highest vector in the
bound inventory. A is the (02003) channel; B,C use the two (03001) highest
vectors in their exported order. These conventions define their scales.

The actual Koszul differential k=sum lambda_a partial_theta_a gives

    k E = -7 A + (28/5) B,
    k A = 0,  k B = 0,  k C = 4 D.

The exact rank sequence is1,1, so the middle invariant cohomology has
dimension3-1-1=1. In basis(A,B,C), the trace row is

    (1, 5/4, 0).

It kills (-7,28/5,0), normalizes A to1, and yields the two-coordinate formula
above after restoring the actual P^2 factors. A normalized instead to unit
highest coefficient would require a corresponding overall trace rescaling.

## How the finite slice proves the invariant statement

The complete adjacent exterior inventory and the declared pure-spinor
coordinate-ring irrep inventory give invariant dimensions1,3,1. The first
two extreme lambda weights force lambda variables24 through31 only. For
such coefficients, every contributing Koszul derivative also has index24
through31; omitted lambda variables cannot contribute to this slice.

The polynomial lowest channels are P^2 H2, P^2 H3, P^3 H1 and P^4. The
first two simple lowering maps vanish on these extreme-weight expressions;
the remaining three are precisely the verified Spin7 action. Their matching
theta highest vectors determine the full Spin11 invariant pairings up to
scale. The resulting three restrictions are independent, as certified by a
nonzero3x3 minor. Thus restriction is injective on this invariant subspace,
and the exact slice differential identities determine the global invariant
complex. This is not extension of a numerical momentum sample.

## Arithmetic and exported evidence

The symmetric-polynomial Gram form uses monomial norm product_a exponent_a!.
Small Gram inverses are computed modulo65521 to propose pairings. Their
rational validity is then certified by23188 exact integer moment equations
and exact harmonic-trace annihilation. These checks, not modular agreement
alone, establish the pairings. The previously verified slice intertwiners
supply covariance. No new unverified Clebsch coefficients are assumed.

After factoring the common P^2, all266240 coordinates of the incoming
identity are checked exactly. The outgoing A and B vanish; C has10 nonzero
monomials and equals240 P^2 before restoring the common P^2. There are1016
changed-coefficient detections in the incoming comparison. All residual
counters are zero.

The sparse coordinate selector is found from an invertible3x3 minor of
actual degree-seven coefficients, not coefficients of a formally divided
polynomial. Its integer adjugate gives numerator(-1,-1,0), denominator96;
all three basis normalizations and its vanishing on kE are checked exactly.
The third coefficient is unnecessary and discarded in the stated formula.
Encoded lambda keys2064384 and2093056 represent sorted seven-tuples of
three-bit indices offset by24; theta masks are8421630 and98558.

Memcheck, synccheck, normal and replay all pass with identical payload SHA
561aae93cdbda0e274295fc66309d84c9d91fbf702607349e8253b5e7a3635b6
for the preceding v2 complex. The v3 payload additionally binds the sparse
selector; use its own validation report for that hash. All scientific basis,
Gram, differential and selector arithmetic runs on GPU. Host work is
compilation, orchestration, artifact I/O and proof assembly.

The earlier single-coordinate rejection remains valid: a cohomology
representative is not automatically its dual functional. The new linear
combination fixes that specific problem without claiming that all source
normalizations or all non-invariant traces are now implemented.
