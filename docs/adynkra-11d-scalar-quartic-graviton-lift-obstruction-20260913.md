# Primitive graviton obstruction for the scalar quartic constraint

Status: exact GPU coefficient witnesses and the following analytic
polynomial-lift argument. This supersedes the optimistic inventory-only
preflight as a candidate-selection result, without invalidating that
zero-momentum inventory. Irreducibility is not proved.

## Precisely bounded conclusion

One scalar U is constrained by a nonzero homogeneous Lorentz-scalar
operator of engineering degree four, with degree(D)=1 and degree(p)=2.
There are no extra parents, gauge identifications or compensators. We ask
for a polynomial or formal-power-series momentum family whose value at
p=0 contains the undressed degree16 graviton65 of U as independent data.

Every such scalar fourth-order constraint fails this necessary lift test.
In particular, both the pure antisymmetrized quartic and every scalar p^2
shift fail. This does not exclude derivative-dressed graviton embeddings,
fields on a characteristic locus, meromorphic/nonlocal changes of basis,
constrained gauge subquotients, or other higher-order tensor constraints.

The field-content statement is not an assertion that every non-null
solution of the quartic constraint is zero. Its generic fiber is large.
What fails is continuation of the specified independent graviton data
through p=0 in the specified local category.

## Input and exact spinor-basis join

Reuse the existing353120-entry int16 highest-weight fixture at exterior
degree16 and doubled weight(4,0,0,0,0). The new GPU witness regenerates its
sorted exterior weight basis and checks every weight and ordering condition.
All1064136 simple-root raising equations vanish, with a nonzero single-
coefficient mutation witness. The highest vector has293816 nonzero entries.
It is therefore a nonzero highest vector of the graviton65, not a random
vector of the same exterior degree or weight.

In this spinor weight basis s=0,...,31, put

    C_(s,31-s) = (-1)^popcount(s & 21),
    G_(s,s)    = (-1)^popcount(s).

C is antisymmetric and C^2=-1. G^2=1 and CG is symmetric. The ten null
Clifford generators are the five Jordan-Wigner creation/annihilation
operators; G is their parity operator. The GPU checks123904 Clifford
matrix entries,112640 entries expressing Chevalley commutators within
these eleven vector directions, and10240 charge-invariance entries.
It also checks symmetry of C times every Clifford direction.

The creation/annihilation matrices have disjoint signed-permutation
supports and nonzero Frobenius norms, so the eleven directions are
independent. Closure under all ten simple-root raising/lowering actions
identifies this as the Spin(11) vector channel. Thus G is a legitimate
choice of non-null momentum direction in this very fixture basis, not
an assumed match to another exported gamma convention.

## Scalar derivative operator in this direction

Take p=t e, where Gamma(e)=G and e^2=1. On the exterior theta algebra set

    D_s = partial_(theta_s) + t (CG)_(s,u) theta_u,
    {D_s,D_u}=2t(CG)_(s,u),
    q = (1/4) sum_(s,u) (C^-1)^(s,u) D_s D_u.

Let c_s=C_(s,31-s) for s<16, and define

    Lambda = -sum_(s<16) c_s partial_(theta_s) partial_(theta_(31-s)),
    L      =  sum_(s<16) c_s theta_s theta_(31-s),
    Z      =  sum_s G_(s,s) theta_s partial_(theta_s).

Expansion of each independent two-coordinate pair gives the exact identity

    q = (Lambda - t Z + t^2 L)/2.

Here [Lambda,L]=16-N_theta and Z commutes with both. No numerical
interpolation in momentum is used in this formula.

In the Clifford algebra, the fully antisymmetrized fourth-order scalar,
normalized as the Weyl-ordered exterior square of q, is

    T4 = q^2 - 4t^2.

Indeed, q is the sum of sixteen commuting orthogonal-plane spin lifts,
each with square t^2/4. Its square has scalar contraction4t^2 and the
remaining degree-four term. There is no degree-two term in the square of
one bivector. This fixes the p^2 shift rather than confusing T4 with q^2.

The published inventory has a unique scalar in Exterior^4 S and no vector
in Exterior^2 S. Consequently the full homogeneous engineering-degree-four
scalar ansatz is a*T4+b*p^2. Reordered D^4 terms are included in this ansatz;
a p*D^2 scalar cannot add another independent channel.

## Primitive degree16 is an exact obstruction quotient

Let P16=ker(Lambda:Exterior^16 S -> Exterior^14 S). Its sl2 strings have
length one, so both Lambda and L vanish on P16. The projection onto the
trivial sl2 strings commutes with Lambda,L,Z and is momentum independent.
It annihilates all other exterior degrees. On this summand,

    q = -t Z/2,
    T4 = t^2 (Z^2-16)/4.

The actual graviton highest vector h lies in P16. Besides the published
absence of65 from U14, the new producer checks this directly: all283888
coefficients of Lambda h vanish.

Suppose U(t) is a polynomial or formal momentum family with U(0)=h.
Project T4 U(t)=0 to P16. Because the coefficient ring has no t-torsion,

    (Z^2-16) projection_P16 U(t)=0,

and evaluation at t=0 requires (Z^2-16)h=0. Higher theta components and
higher powers of t cannot cancel this residual: they are removed by the
commuting primitive projection. This is the reason a favorable p=0 kernel
alone is insufficient.

## Exact residual and shifted constraints

The squared-norm histogram of h by Z eigenvalue is:

| Z | exact squared coefficient norm |
| --- | --- |
| -12 | 48787200 |
| -8 | 170755200 |
| -4 | 310464000 |
| 0 | 372556800 |
| 4 | 310464000 |
| 8 | 170755200 |
| 12 | 48787200 |

All other bins are zero. These are sums of squares of real integer
coefficients, not an indefinite physical inner product.

There are176040 nonzero coefficients of (Z^2-16)h among353120 coordinates.
The first recorded residual is2560 at coordinate0. Thus the pure T4
constraint fails the lift test.

For a*T4+b*p^2 the necessary residual is

    [a*(Z^2-16)/4+b] h =0.

The histogram contains four distinct Z^2 values0,16,64,144 with nonzero
coefficients. No nonzero linear polynomial in Z^2 can vanish on all four.
Hence every nonzero scalar fourth-order constraint in this ansatz fails.

The same reasoning gives a useful bounded lower limit. Within the algebra
generated only by q and p^2, a homogeneous polynomial annihilating these
primitive graviton data must have at least the seven q/t roots
0,+/-2,+/-4,+/-6. Its degree in q is at least7, corresponding to at least
fourteen spinor derivatives. This is a necessary condition in that
specified scalar polynomial subalgebra, not an existence theorem at14,
and not a bound on arbitrary tensor-valued superfield constraints.

## Scope of the graviton statement

The paper gives multiplicity one for65 in U16. If the evaluation at p=0
of a Lorentz-covariant polynomial kernel contains this undressed graviton
as a representation, it must contain its actual highest vector h. The
failed one-direction continuation therefore excludes that possibility.
This does not exclude a derivative image that vanishes at p=0, or a
formulation whose graviton is represented only after gauge equivalences.

All coefficient checks ran in memcheck,synccheck,device,replay modes.
The analytic implications above are written proofs bound to the witnesses,
not statements automatically checked by a formal proof system.

Published inventory premise: Gates, Hu and Mak, sections3.1 and4.3,
https://arxiv.org/pdf/2002.08502 . No new character decomposition is claimed.
