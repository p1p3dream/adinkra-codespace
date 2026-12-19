# Matched hook31000 extraction anchors

## Result and precise scope

The construction now has two matched reduced extraction rows in the frozen
rational Cartan convention. These rows act on source vectors in the same
canonical exterior representation used by the seed and lowering producers.
They do not silently identify coefficient-dual, physical-component, and
exterior-state conventions.

Let u45 and u10 be the exported, jointly normalized theta12 highest vectors.
For a source vector X in the matching weight space, the highest output
coefficients of the normalized hook projection followed by cubic contraction
at p=z are

    (F projection X)_12 = dot(u45,X)/8279040,
    (F projection X)_01 = dot(u10,X)/39739392.

The dot uses the orthonormal ordered exterior monomial basis. Its appearance
is derived from invariant adjoint normalization below, not from an assumed
raw transpose. The complete coefficient arrays for both rows are exported;
the other53 target rows have not been expanded.

## Lie and pairing conventions

The vector basis is(z,v1,...,v5,w1,...,w5), with G(z,z)=1 and G(vi,wi)=1/2.
The short-root generators and their spin Clifford join are frozen in the
contract. There are112640 exact short-root Clifford-covariance equations,
123904 Clifford-metric equations and6050 vector metric-invariance equations.
The existing640 long-root spin joins identify the half-commutator convention.
All residuals vanish. Nonzero covariance equations supply480 zeroed-action
negative-control detections.

The common longest Weyl element is a product of the five short-root Weyl
operators. On the vector representation it is minus the exchange of vi and
wi, and sends z to-z. On spinors it is the invariant antisymmetric matrix
C, with C_(i,31-i)=(-1)^popcount(i&21). All32 spin and11 vector actions are
checked directly, using finite exponentials for the vector generators.

For the source, use the induced invariant exterior form B_U=exterior^12 C.
For the hook, use B_H=(2G)^tensor5 restricted to the ordered tensor realization.
The factor2 in each vector metric is an explicit normalization choice. With
N_U the ordinary exterior dot and N_H the ordered tensor norm with weight2
for each z slot, the Weyl element R obeys

    B_U(x,Rx)=N_U(x,x),
    B_H(t,Rt)=-N_H(t,t).

The induced determinant signs are checked on every stored source coefficient.
This is why the invariant adjoint has the negative normalization below.

## Matching rather than independent rescaling

The tensor highest seed is4 v1^4 tensor v2 minus the four ordered terms with
one v2 among the first four slots and v1 last. It is a trace-free[4,1] hook
of highest weight31000 and has N_H norm20. Its image under j is the exact
unrescaled theta12 seed from the sealed lift, whose N_U norm is137984.

Both realizations undergo the same three short lowerings in axis1; the10
branch undergoes one additional lowering in axis2. The same three D5 Casimir
factors are then applied in both realizations. After each step, BOTH vectors
are divided by their COMMON signed integer gcd. The retained divisors are

    45: 1,2,3,2,4,-32,
    10: 1,2,3,-1,-2,4,46.

Thus the relationship j(t)=u is preserved throughout. The source and tensor
outputs are both nonzero and annihilated by every positive D5 root.

The norms and contraction amplitudes are

| branch | N_U(u,u) | N_H(t,t) | highest contraction coefficient |
| --- | ---: | ---: | ---: |
|45|496742400|72000|60|
|10|10729635840|1555200|270|

Both norm ratios equal137984/20=34496/5, checked as exact reduced integer
fractions. The invariant adjoint therefore satisfies

    j^dagger j = -34496/5,
    projection = -(5/34496) j^dagger.

The projection is the normalized left inverse onto the chosen hook. By the
common Weyl relation it is also the normalized contravariant adjoint, which
justifies the displayed dot-product rows. Classical B5-to-D5 multiplicity-free
branching gives a single45 and a single10 in this hook. Other hook branches
cannot contribute to the two-form target. Orthogonal complements of the
embedded hook are annihilated by the projection.

At p=z, G(z,z)=1 makes contraction exactly H_000a;b-H_000b;a. Every121 output
entry is checked: the45 tensor has only entries12 and21, with values60 and-60;
the10 tensor has only01 and10, with values270 and-270. This fixes the relative
branch normalization in the declared basis.

## Arithmetic and remaining join

All scientific construction, convention joins, normalization gcds, norms,
highest tests and contraction arithmetic execute on GPU. The largest raw
coefficient is69552. Exact norm accumulation rejects coefficients above100000;
with the bounded source and tensor dimensions all sums fit signed64. Rational
normalizations are compared after gcd reduction rather than overflowing cross
products. No modular rank inference is used in this anchor gate.

The separate validation receipt requires memcheck, synccheck, normal and replay
with identical payloads. Compilation, orchestration, hashing, artifact I/O and
proof assembly are host work.

A conversion to a different physical gamma/vector basis remains unjoined.
The55-row expansion, adjacent auxiliary supersymmetry joins, gauge kernel and
origin-module behavior are not supplied by these two reduced rows. No off-shell
closure or irreducibility conclusion follows from this normalization gate.
