# Exact degree-two lifting inverses for the first two fermion differentials

September 12, 2026.

## Purpose and boundary

The remaining W-to-F supersymmetry block requires solving homogeneous
quadratic residuals in the finite fermion resolution. This certificate
constructs factored rational right inverses on the images of its first
two differentials in that degree. These inverses remove that specific
linear-algebra obstacle. They do not yet construct the W-to-F block or
any higher closure operation. No off-shell or irreducibility theorem
is asserted.

The floating-spectrum diagnostics were used only to suggest annihilator
roots. None of their floating eigenvalues or rounded multiplicities is
used as proof. All final identities below are exact integer identities.

## Coordinates and differential matrices

Use the pinned Clifford-rotated exterior coordinates from suite66.
Additionally rotate a coefficient of the linear monomial p_c by Gamma^c,
and a coefficient of p_a p_b, a<b, by Gamma^a Gamma^b. For p_a^2 the
quadratic spinor rotation is the identity. These are invertible signed
permutation changes of basis on every coefficient space.

The differential matrix then factors as a scalar rational matrix tensored
with the spinor identity. Write it as D/s, with the integer numerator D:

- first differential: s=90, D has3630 rows and1815 columns;
- second differential: s=165, D has10890 rows and3630 columns.

The first source uses all165 triple coordinates before removing its
11 polynomial copies of the gamma-cube line. The actual source is the
Pi3 image. The second source uses all330 quadruple coordinates.

For a source form I, source monomial p_c, output form K, and quadratic
monomial p_a p_b, the entry is zero unless c is one of a,b and the other
axis d belongs to I. Otherwise it is

    (-1)^(|I|-1) CliffordSign(d,c) P_s(K,I without d),

where P90 is the certified pair projector numerator, P165=165I-J165,
and CliffordSign(d,c) is +1 for d<c, -1 for d>c, and eta_d for d=c.
This directly follows from the pinned gamma-word identities. No null
momentum or finite-field specialization appears.

Let W be the diagonal Fischer monomial weight,2 on squares p_a^2 and1
on mixed monomials. Both matrices satisfy the complete integer Gram join

    D^T W D = s K.

The GPU checks every entry of this identity. W is positive definite,
so ker K=ker D over Q. This ordinary positive-Gram argument concerns
coefficient coordinates, not the spacetime signature.

In the same coordinates, D^T W/s is the geometric Fischer adjoint of
the differential: projected exterior multiplication by the momentum
derivative, with eta_a and the pinned gamma transpose sign. Thus the
factored inverses below are polynomial differential constructions in
these coefficient spaces, with no inverse momentum and no null chart.

## The exact integer Gram operators

Index a source coefficient by (I,c). For source output index (J,d),

    K[(J,d),(I,c)] = A(J,I) indicator(d=c)
      + indicator(d in I, c in J)
          (2 indicator(d=c)-1) P_s(J without c,I without d).

For the first differential A=A90 from suite66; for the second A=B165.
The GPU builds K independently from this formula and verifies the Gram
join against the explicitly constructed D. Maximum absolute K entry is820.

Define root lists

    first:  (20,24,128,150,360),
    second: (189,585,657,825).

Let c be the product of the respective list, and define the polynomial
H by

    t H(t) = c - product_lambda(lambda-t).

These are polynomials with integer coefficients, of degrees4 and3.
The products c are3317760000 and59928994125. The GPU exports the complete
integer matrices H(K) and R=cI-KH(K), and verifies

    K R=0

on every matrix entry. This is an exact annihilating-polynomial
certificate, not a claim based on rounded eigenvalues. Moreover R/c is
the projector onto ker K: KR=0, and Rv=cv whenever Kv=0. The GPU verifies
its trace, giving nullities341 and462. The first341 include11 ambient
source gamma-cube directions, leaving the expected330-dimensional
minimal-source kernel. The matrix ranks are therefore1474 and3168.

## Explicit right inverses on the required images

For a quadratic residual Y in im(D/s), define

    Lift(Y) = H(K) D^T W Y / c.

Then (D/s)Lift(Y)=Y. Indeed, write Y=Dv/s. The Gram identity gives

    Lift(Y) = H(K) K v/c = v-Rv/c.

Since KR=0 and ker K=ker D, DR=0. This proves the claimed equation
without dividing by momentum. The first lifted result belongs to imPi3:
D annihilates the gamma-cube source line, so D^T W lands in its orthogonal
complement, and the polynomial H(K) preserves that complement. The
constant projector and gamma-cube annihilation identities are those of
suite66, now applied coefficientwise in momentum.

These formulas include the full residual spaces of the specified degree.
They do not assert that arbitrary target tensors lie in the differential
image. Membership must come from the chain residual and must still be
checked when the remaining W-to-F block is exported.

## Why the FP64 products are exact

FP64 is used as an exact integer multiplication engine here, not as an
approximate rank solver. The Gram inputs have integer magnitude at most
32767, so a conservative absolute dot-product bound is

    10890 * 2 * 32767^2 < 2^53.

Every product and every possible partial sum is an exactly representable
integer. The same holds for all cuBLAS accumulation orders.

For products K B in the polynomial evaluation, split signed B into
15-bit integer limbs. H matrices are required to fit in30 bits and R
in45 bits; exceeding either bound invalidates the result. Each limb
product has conservative absolute dot bound

    3630 * 2000 * 32767 < 2^53,

with the actual maximum K coefficient checked against2000. FP64 limb
results are checked finite and integral, converted exactly to int64,
and recombined using checked signed shifts/products and accumulation.
There are no tolerance comparisons. The observed largest limb dot is
31223808 and the largest H coefficient is175653360.

Optimization skips the initial zero-polynomial multiplication, uses only
the certified necessary limb counts, and aggregates counters/maxima by
warp. The exported K,H,R matrices before and after optimization are
identical, with matrix-payload SHA256

    85c9226aec686fe90370ef2db6556942ec28d87cda6320e4c25c5b92c4121d35.

Diagnostic counts differ because the optimized version performs fewer
limb products. Ordinary repeated runs of the final version must match
in both complete reports and complete payloads.

All custom kernels are checked for zero shared memory. cuBLAS uses its
own optimized library kernels; no claim is made that those use zero
shared memory. Full memcheck and synccheck runs cover the executable,
including library calls. CPU work is compilation, launches, input/output,
and hashing, not matrix arithmetic. Provenance binds the full suite72
index and the exact fermion-resolution input.

FQUADIV1 stores two records, each with dimension, scale, constant c,
and row-major int64 K,H,R, followed by the validation Stats record.
The factored D and W are specified by the formulas and sealed code.
