# Trace-inclusive metric gauge identity for the rank120 image

## Exact bounded result

Let F be the polynomial rank120 image operator of the preceding preflight.
Let iota: Sym^2_0(V) -> Lambda^16(S) be the bound graviton intertwiner,
and let Omega be the normalized primitive Lorentz scalar exterior fixture.
This Omega is a field polynomial. Its conversion to a Clifford matrix was
performed explicitly and is not identified by assumption with Omega(D).

Define, for an unconstrained symmetric tensor h,

    U(h) = iota(h - tr(h) G^(-1)/11) + (21/11) tr(h) Omega.

Then F U(p tensor xi + xi tensor p) = 0 as a polynomial superspace
identity. The transverse graviton image is nonzero at generic momentum.
This is an abstract symmetric-tensor gauge identity, not yet a convention
join to every field in the physical component K, a full supergravity gauge
complex, or a physical cohomology calculation.

## Scalar projection with its normalization preserved

At p=e=z/sqrt(2), the reference tensor is

    T10 = 2 z^2 - 4 v5 v(-5).

It contains both a Spin(10) 54 component and a scalar. Its scalar part is

    S10 = 2 z^2 - (4/5) sum_i vi v(-i).

The quadratic Spin(10) Casimir has eigenvalues 20 and 0 on these summands.
Consequently X=(C_D5-20)h10=-20 iota(S10). The producer evaluates this
without dividing out its coefficient content. All twenty positive-root
images of X vanish. Independent scatter/gather checks verify the raising
maps used in constructing the Casimir action. Only after conversion and
application of the quotient numerator are the three output contents
removed, and those contents are retained in the receipt.

The three inputs are X, Omega, and Omega16_pair=L^8/8!. At unit momentum,
the projector numerator is the charge-6 restriction of A+660. Its omitted
factor E6(6)=87178291200 is common and nonzero. The output contents are

    9367142400, 55756800, 283140.

The normalized first and second arrays agree; the second and third are
negatives. Every one of 3140062 coordinates is checked over the integers.
The content joins are checked on device:

    content(X)=168 content(Omega),
    13 content(Omega)=2560 content(Omega16_pair).

Thus F iota(S10)=-(42/5) F Omega. Changing the normalized coefficient from
one to two produces 720 nonzero residual coordinates, a negative control.
The modular rank-one screen is exploratory evidence only; the exact
coordinate identities and retained contents establish the positive result.

## Longitudinal scalar and the other ten parameters

The conventions are G(vi,v(-j))=delta_ij and G(z,z)=2, so

    G^(-1)=(1/2)z^2+2 sum_i vi v(-i),
    e tensor e-G^(-1)/11=(5/22) S10.

For xi=e, the gauge tensor 2 e tensor e has trace two and traceless part
(5/11) S10. Its image under U and F is therefore

    (5/11)(-42/5) F Omega + 2(21/11) F Omega = 0.

The preceding preflight already checked zero on a nonzero mixed
longitudinal vector; Spin(10) covariance supplies all ten transverse
parameter directions. These directions and xi=e span the full vector
parameter space. No claim that h10 itself is a scalar is used.

## Global extension and limitations

All terms in U have theta degree16 and no momentum coefficients. F is a
homogeneous Lorentz-scalar polynomial in the covariant derivatives and
momentum. The common theta-degree rescaling transports the complete unit
ray identity to every nonzero rescaling of e. Lorentz covariance transports
it across the nonnull locus. Matrix entries of F U(delta h) in the finite
exterior superfield are polynomial in momentum and linear in xi. Vanishing
on this dense locus proves the global identity, including null momentum.
It does not prove that F has nonzero image on the null cone. Momentum
factors must be checked before interpreting this as a physical curvature.

There are still no certified three-form or gravitino embeddings into this
image, no full component convention join, no null physical cohomology, and
no finite local prepotential resolution. Generic super-little-group
simplicity is not a completed irreducible supergravity formulation.

## Receipts

The v1 calculation was a modular span preflight. The v2 calculation adds
6280124 exact coordinate checks, 10671680 independent raising-gather checks,
10671680 scalar raising residual checks, and 720 mutation failures. Both
normal runs, exact replay, memcheck and synccheck passed. Scientific linear
algebra ran on the GPU; compilation, file operations and hashing use the
host. These small jobs are not a claim of continuous peak GPU utilization.
