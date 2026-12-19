# Nonzero null symbol and the physical boundary of the rank120 image

## Scope

This evaluates the reduced polynomial operator Fhat120 at a fixed nonzero
complex null momentum. The calculation determines its pointwise image,
not the specialization of a coherent image sheaf, not the cohomology of a
prepotential complex, and not an off-shell supergravity formulation.

## Convention-fixed null Clifford algebra

Use the null gamma matrix with canonical vector index1. With C the bound
charge-conjugation matrix, the bilinear B=C Gamma1 has radical spanned by
D0,...,D15. The active generators are t_i=D_(16+i), i=0,...,15. The device
checks all 1024 entries against the actual bound gamma payload. On the
active block, the only nonzero pairings are

    B(t_a,t_(15-a)) = -(-1)^popcount(a & 5).

Write r_a=D_a. The invariant quadratic operator in the bound normalization
is q=-(1/2) sum_a c_a r_a t_(15-a), with
c_a=(-1)^popcount(a & 21). This normalization agrees at the unit nonnull
fibre with q eigenvalue -sum_a (-1)^popcount(a) n_a, since the nonnull
pair metric is -c_a (-1)^popcount(a). No field-to-operator identification
is used for A here: A is the original primitive D-symbol divided by 256.

The primitive scalar fixture is supported entirely on monomials containing
eight radical and eight active indices, as checked for every nonzero term.
This is also forced by its zero weight for the first Cartan coordinate.
The algebra is C_active graded-tensor Lambda(R), with dim(R)=16 and
C_active=Cl16=Mat256 over the complex numbers.

## Reduction to a 256 by 256 matrix

Powers of sum r_a t_(15-a) are its antisymmetrized active products paired
with exterior radical products. Clifford contractions internal to a power
cancel because the radical indices antisymmetrize a symmetric bilinear.
For the even powers8 and16, the signs from collecting radical variables
and reversing the active order are both positive. Thus

    q^16 = (16!/65536) r_top t_top,
    q^8 A = (8!/65536) r_top M.

For each primitive term x r_R t_T, let K be the complement of R in the
sixteen radical indices, and let BK reverse its sixteen-bit mask. Its
contribution to M is

    x product_(a in K)c_a sign(r_K wedge r_R) Weyl(t_BK) Weyl(t_T).

These are exactly the terms accumulated by the producer. It checks every
one of the 16777216 active Clifford-word/state actions by independent packed
and sequential paired antisymmetrization, including words of every degree.
The null metric is joined independently to the prior gamma matrices.

Since Fhat120|null=660q^16-135135q^8 A, its active numerator is

    N = 660(16!/8!) t_top - 135135 M,
    16!/8! = 518918400.

The v3 certificate checks the complete integer matrix after removal of its
positive content 68497228800. The answer is

    N/content = 5 Gamma_* - 2 I,
    Gamma_*|u> = (-1)^popcount(u)|u>.

Its eigenvalues are 3 on 128 basis vectors and -7 on the other 128. The device
checks both inverse identities using the integer diagonal matrix with
entries 7 and-3:

    (N/content) J = J (N/content) = 21 I.

This proves exact invertibility, not merely a modular rank lower bound.
Changing the constant term is detected on all 256 diagonal entries.

## Pointwise image, kernel, and why this is not the physical module

Right multiplication by r_top times an invertible active matrix kills every
positive radical degree and is an isomorphism from active degree 0 onto
C_active tensor Lambda^16 R. Therefore the reduced operator has exact
ordinary scalar-superfield rank 65536 at nonzero null momentum. Its kernel
has dimension 2^32-65536. Its image is the entire top radical layer.
This also proves that no additional factor p^2 divides Fhat120 globally.
Lorentz covariance transports the fixed-null calculation to the nonzero
complex null orbit. The origin is not covered by that transport argument.

The prior bound physical Clifford representation S has dimension 256 and
Spin(9) content(44+84 |128). The top radical exterior power is trivial under
Spin(9). Consequently this null image is the regular active Clifford module

    End(S) = S tensor S*,

not S itself: it has 256 copies of S as a supertranslation module. Moreover
an equivariant map from this image to S would require a Spin(9)-invariant
linear functional on S*. There is none, since S contains no trivial
Spin(9) representation. Thus the pointwise image alone has no nonzero
Spin(9)- and supersymmetry-equivariant quotient isomorphic to the desired
physical S. This is a bounded obstruction to that particular image as the
physical carrier, not a universal no-go theorem for gauge cohomology.

In particular one must not conflate the pointwise image with the fibre of
an image module before specialization. Additional constraints, torsion,
other fields, and a complex with nontrivial cohomology can change the
question. Those are not computed here. The paired Ghat=-Fhat at s=0 does
not give exactness on the null fibre merely because generic exactness held.

## Next direction

The previously certified radical layer J^2/J^3 has a different multiplicity
factor: S* tensor Lambda^2 R. Its 84 channel does supply the invariant line
needed for the physical S comparison. That existing on-shell construction,
not this top-layer image, is the more direct starting point for finishing
polynomial gauge/prepotential presentation and convention joins. Generic
simplicity of the rank120 image was a legitimate experiment, but it must
not be advertised as physical supergravity irreducibility.

## Validation boundaries

The v1 producer failed its exhaustive word calibration because its packed
16-generator creation mask used the wrong bit slice. It is retained as
rejected evidence. The corrected v2 reproduces the exploratory matrix; v3
adds the complete integer normal form, two-sided inverse and mutation tests.
All four v3 modes must pass before this proof is accepted. The reduction
from the null algebra to the small matrix is the written argument above,
not a replay of a 2^32-dimensional matrix. GPU kernels perform arithmetic;
host compilation, I/O and hashing remain host work.
