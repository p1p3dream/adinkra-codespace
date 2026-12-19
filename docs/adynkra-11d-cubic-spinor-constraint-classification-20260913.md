# Non-null classification of homogeneous cubic spinor constraints on scalar U

Status: analytic Clifford-algebra argument using the already certified
quadratic scalar operator and graviton chirality histogram. No new GPU
computation is claimed. This is one target channel, not every cubic tensor
constraint and not irreducibility.

## The complete spinor-target ansatz

Assign engineering degree1 to D and2 to p. The published inventory gives
Exterior^3(S_32)=32+1408+3520, each once. Also V_11 tensor S_32 contains
one32 and one320. Thus the homogeneous engineering-degree-three operator
from a scalar U to a spinor32 has two PBW channels: the scalar-bivector
contraction of the antisymmetric D^3 term, and Gamma(p)D. No compensators,
gauge quotients, or additional parent variables are included.

At a non-null momentum let q be the quadratic scalar Clifford element
already used in the quadratic/quartic tests. For a Clifford vector v put

    A(v)=[q,v].

A is proportional to Gamma(p) and is invertible on the32-dimensional
space of generators. The antisymmetric cubic element is

    q wedge v = (qv+vq)/2 = vq + A(v)/2.

After rescaling a nonzero cubic coefficient, the full two-channel ansatz
therefore imposes, for every vector v,

    C_d(v) U = [vq+d A(v)] U =0.

The pure antisymmetric cubic is d=1/2. The case with no cubic coefficient
is separately just A(v)U=0 for all v and has zero non-null kernel.

## Complete non-null kernel classification

Normalize the momentum magnitude to1 over the complex numbers. In a
Clifford Fock module on16 fermionic modes, q has eigenvalue k-8 at
occupation degree k. Its adjoint action on creation/annihilation operators
has eigenvalues+1/-1. Thus

    C_d(a_j^+) = a_j^+ (q+d),
    C_d(a_j^-) = a_j^- (q-d).

For a vector in degree k, the corresponding coefficients are k-8+d and
k-8-d. At an interior degree0<k<16, no nonzero vector is killed by all
creators or by all annihilators. Hence a surviving vector requires both
coefficients to vanish: d=0 and k=8.

At k=0, all annihilators vanish already; the creators require d=8.
At k=16, all creators vanish already; the annihilators again require d=8.
Different k sectors cannot cancel in any individual creation or annihilation
constraint because they land in different degree sectors.

Therefore:

| parameter | kernel in one simple Clifford module |
| --- | --- |
| d=0 | degree8, dimension binomial(16,8)=12870 |
| d=8 | degrees0 and16, total dimension2 |
| any other d | zero |

The full scalar superfield is2^16 copies of the simple ungraded Clifford
module at non-null momentum. The two exceptional full-fiber dimensions are
843448320 and131072. These are algebraic non-null fibers, not off-shell
gravity field counts or Lorentz-irreducibility claims.

In particular the pure cubic spinor constraint d=1/2 has zero non-null
kernel. Omitting the Gamma(p)D correction would miss the two exceptional
families, so it would not classify the full third-order spinor ansatz.

## Independent algebraic check of the generic exclusion

In an orthonormal Clifford basis v_i, with32 generators, the standard
grade-two identity gives

    sum_i v_i q v_i =28q,
    sum_i v_i A(v_i) = -4q.

Multiplying all C_d(v_i)U=0 by v_i and summing yields

    (32-4d)qU=0.

For d!=8 this forces qU=0. If also d!=0, the original equations and
invertibility of A imply every Clifford generator kills U, hence U=0.
For d=0 the equations are precisely equivalent to qU=0. This independently
checks all cases except the explicit extremal d=8 Fock kernel.

## Both exceptional families fail the undressed graviton continuation gate

Use the primitive degree16 projection and momentum line p=t e from the
sealed scalar-quartic graviton test. On that projection,

    q=-t Z/2.

For d=0, qU=0 implies Z h=0 for any formally/polynomially extendable
initial graviton vector h. The certified histogram has nonzero coefficients
at Z=+/-4,+/-8,+/-12, so this condition fails.

For d=8, the generic kernel satisfies (q^2-64t^2)U=0. For a polynomial or
formal solution this identity holds over the original coefficient ring:
it holds after inverting t, and the ambient module has no t-torsion.
Projecting to primitive degree16 and cancelling t^2 forces

    (Z^2-256)h=0.

All nonzero bins of the verified graviton histogram have
Z^2 in {0,16,64,144}, so this condition also fails.

Thus every nonzero operator in the stated two-dimensional cubic spinor
ansatz either has zero non-null fiber or fails the undressed independent
graviton continuation criterion through p=0. This does not exclude a
derivative-dressed graviton, a constrained gauge quotient, a compensator
construction, or the1408/3520 cubic target channels.

The next useful reduction experiment should change a stated assumption,
not call this a universal no-go or automatically increase scalar order.

Published channel inventory: Gates, Hu and Mak, section4.3,
https://arxiv.org/pdf/2002.08502 . Exact graviton input: the already sealed
scalar_quartic_graviton_lift_obstruction_v1 receipt. The Fock argument and
operator classification above are analytic, not a new expanded GPU replay.
