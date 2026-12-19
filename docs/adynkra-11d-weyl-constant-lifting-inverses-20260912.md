# Constant-degree right inverses for the finite Weyl resolution

## Statement and scope

For each of the nine nonzero differentials in the finite Weyl resolution,
this certificate supplies an explicit right inverse on its degree-one
image. It verifies the inverse identity on a spanning set of the entire
constant source, not only highest-weight witnesses. These operators are
intended for constructing the remaining W-to-W quadratic homotopies.
They do not themselves provide those homotopies or off-shell completion.

Write Hr for the existing Young projector on bidegree(r,2), G for metric
insertion, L for trace, PiW for the Weyl projector, and Q3 for removal of
the G-squared vector sector. The source projectors are

    P3=Q3 H3,  Pr=Hr for r>=4.

The target projector is PiW H2 at r3, Q3 H3 at r4, and H_(r-1) later.
The actual differential is d_r=P_target delta_x on im P_r, with

    delta_x=sum_a eta_a p_a contraction_x(a).

On linear momentum polynomials define

    E_p=sum_a eta_a wedge_x(a) partial_(p_a).

This E_p is not the biform column-transfer operator also called E in the
shared library. Put B_r=P_r E_p d_r. Define

    I3=(4+GL)/8,
    I4=(156+G^2 L^2)/520,
    Ir=(r-1)/((r-2)(r+1)) for r=5,...,11.

The verified identity is

    I_r B_r = identity on im P_r.

Consequently J_r=I_r P_r E_p is a right inverse on the degree-one image
of d_r: if Y=d_r v for a constant source v, then J_r Y=v and d_r J_r Y=Y.
No inverse is claimed on arbitrary target polynomials outside that image.

## Complete spanning-set certificate

For every ambient coordinate basis element of bidegree(r,2), construct
P_r e exactly using the sealed double-form library. Divide out the common
integer content of its nonzero coefficients. This only rescales a
spanning generator by a nonzero rational scalar. Every resulting source
column is nonzero and has bounded coefficients.

Apply delta_x, the full target projector, E_p, the source projector, and
the displayed inverse polynomial. The complete sparse difference from
the source column is required to vanish. All components are accounted
for, including those not originally present in the input column. The
checked column counts for r3..11 are

    9075,18150,25410,25410,18150,9075,3025,605,55.

Total108955. There is no extrapolation from a sequence of zero kernels,
no character-only completeness argument, and no floating eigensolve.
The earlier12 witness eigenvalues motivated these formulas but are not
a substitute for this complete-column check.

## Normalizations and arithmetic

The shared Young routine returns2r(r+1) Hr. Each exceptional trace
projector routine returns180 times the desired projector. All factors
are retained in B_r, and the inverse coefficients are read from the same
GPU buffer that is exported in the payload.

Exact signed integer sparse arithmetic runs on the GPU. The existing
library bounds every retained coefficient by10^12. Projected primitive
input coefficients are additionally bounded by1000 before the large
final comparison scale is applied. The largest such scale is89856000;
all intermediate products therefore fit signed64-bit arithmetic. Capacity
and arithmetic bounds fail closed. No modular rank estimate is used.

The initial complete run used capacity2048 and batches of512. Its maximum
observed sparse support was55. The optimized implementation uses capacity64
and batches up to32768, retaining all capacity checks and coefficient
coverage. The ordinary optimized report is compared with the original
before sealing. Custom kernels are checked to use no shared memory;
complete memcheck and synccheck, and exact ordinary replay, are required.

## Export and boundary

WCONINV1 contains the biform Stats record, the complete Coverage record,
and nine rows of four int64 values. Each row specifies the coefficients
of(identity,GL,G^2 L^2) and a positive common denominator in the inverse
polynomial. These exact values are used in the full recovery check.
The differential and projector formulas are provenance-bound to the
existing finite Weyl resolution through the incoming certificate index
and recursively hashed double-form library.

This is a finite operator inverse certificate. The next calculation must
still construct the actual W-sector quadratic residual, apply this
inverse, and verify every closure coefficient and the terminal condition.
It does not certify the W-to-G momentum-linear quadratic block, A3/A4,
full curved supersymmetry closure, or off-shell irreducibility.
