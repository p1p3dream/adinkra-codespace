# The Cartan kernel carries the wave but not the ordinary gauge tower

Use complex polynomial momentum space X of dimension 11, vertex o,
X* = X minus o, and its punctured null cone Z. Local depths and
projective dimensions are at o. Use the [ambient premise for N](../../p05_117_transverse_restriction_20261212/regular/strict_parent/README.md)
and the Cartan restriction of [SATURATION](SATURATION.md). All the
field modules below are after **incoming** gauge and before equations.
Write

    N = coker D²_A  ->>  C = coker D²_B  ->>  Ctf = C/S,
    S = T-torsion(C),   K0 = ker(N -> C),   M = ker(N -> Ctf).

These are strict charge modules by the actual anticommutation with
D. No choice of relative transformations is needed. The generic rank
of M is (5146−3793)·2^32. This is the full generic Cartan kernel, not
the single selected isotype. Here is the origin result:

    pd K0 = 1,     pd M = 9,     pd Ctf = 10.

**None** of the equivariant, all-charge intermediate sheaves
K0|X* ⊆ Y ⊆ M|X* admits an extension with the ordinary metric gauge
tower. That tower has pd 3, positive Tor dimensions (98,11,1);
no independent Lorentz or Weyl parameters are included. The test
does not assume the intermediate module is a split summand. In
particular an extension supported differently just at the origin
cannot repair the discrepancy.

## Why this kernel matters for waves

On X* the maps N -> Ctf are surjections of bundles. Thus M embeds
on fibres. The equation induced from D³_A with the original free
ambient target has precisely the ordinary kernel on M at each
nonzero null point: the entire ordinary wave already restricts
to zero in the specialized Cartan field quotient by the
[boundary calculation](../../p05_full32_cartan_boundary_minor-20261203.md).
Off the cone the ordinary equation has zero kernel. This statement
uses the actual map to the ambient target, not an identification of
minimal equation generators at zero.

There is also a test beyond the interval. Suppose a bundle on X*
maps to N with generic image M_K and the same generic rank. If its
equation factors through this map and its solution space must
**inject** into the ordinary solution space on every fibre, the map
is fibrewise injective (every kernel vector solves). It factors into
M by torsion-freeness of Ctf, so by equal rank it is an isomorphism
onto M on X*. Such a realization is excluded too. Extra equations
detecting the kernel independently or a different generic image do
not meet these hypotheses.

## Depth before saturation

Write I = ker(A -> B) on coefficients. The incoming complex of B
is exact over T in ghosts 0 to 2. Indeed D⁰ is generically injective.
Its cokernel is locally free off zero by constant rank, has depth at
least ten and so is torsion-free. The induced D¹ from it is generically
injective and hence injective. The next cokernel is free off zero
by the ghost-one vanishing on X*, has depth at least nine and is
torsion-free. Again use generic injectivity for D². This proves
depth C >= 8; the reference resolution gives depth N >= 8.
The rank inputs are those of [SATURATION](SATURATION.md).

Consequently K0 is coker(D²_I): any representative mapping to a
boundary can be changed by a lifted boundary, and any ambiguity from
a closed B parameter lifts from ghost one by exactness. Since I_1=0
and both incoming complexes are exact, D²_I is injective over T.
Thus K0 has a length-one free presentation. Its first Betti number
is dim H²(I(0)): at the vertex use the long exact sequence of the
degreewise split coefficient restriction. H¹(A(0)) of dimension 11
injects into H¹(B(0)) of dimension 880; H²(A(0)) of dimension 98
maps with rank 32 by the [spinor arrow](../../p05_117_origin_raw_gauge_20261209/cartan-spin32-arrow.md).
Hence β₁(K0) = 880−11+98−32 = **935**. In particular K0 has depth
ten. This is not the result of substituting into a saturation.

## Actual torsion layers

On X*, q² S = 0. The two layers qS and S/qS are homogeneous bundles
on Z. Denote the stabilizer of a null **vector** by L ⋉ U with
L=Spin(9) and U the abelian vector group V of dimension nine
([frame](../../p05_117_reflexive_wave_vertex_20261208.md)).
Let W = 44 + 84 + 128 be the 256-dimensional active Clifford
simple as an L-module. From the [literal slots](../../p05_full32_cartan_null_solution_surplus-20261203.md),
[exhaustion](../../p05_full32_cartan_artinian_null_exhaustion-20261203.md)
and [normal orders](../../p05_117_gauge_complex_diagnostic_20261210/adjacent/PROOF.md),
the fibres, in increasing radical count c, are W times:

| layer | (count, multiplicity type) | dimension with W |
|---|---|---:|
| qS | (1,1), (2,9) in parameter coordinates | 2560 |
| S/qS | (4,16), (5,1), (5,16), (5,36), (6,9) in field coordinates | 19968 |

Indeed the connecting isomorphism H²(B at k) -> S[q] at the
normal DVR sends x to [D lift(x)/q]. The first Bockstein is its
reduction into H³(B at k). Its kernel corresponds to qS by the
length-one and length-two table. Exactly the scalar and vector
parameters are in this kernel. Also S/qS injects into H³(B at k)
because Ctf is locally free there. These are natural maps of the
stabilizer, not just dimensions: one can first use reduction by
the invariant q on X* and then take the fibre, since the layer
ranks are constant on the orbit. Replacing q by −4δ only changes
a unit. The ordinary +2 is not that derivative.

In each fibre the [actual shears](../../p05_full32_cartan_null_rotation_obstruction-20261203.md)
lower radical count by one on cohomology, while the sixteen active
charges preserve it. Hence the increasing count filtration is
stable and U acts trivially on the graded pieces. For any given Y,
filter S' = Y/K0 inside S by intersection with qS then projection
to S/qS, then by those counts. Constant-rank subquotients on the
orbit are bundles. Each resulting nonzero graded piece is a sum
of W tensor R for R in {1,9,16,36}: the active matrix algebra forces
whole W factors and the compact action then splits multiplicities.
This only uses the active algebra on each graded piece. It does not
assume the whole filtered shear action splits.

## Cohomology control without a choice of splitting

For an inflated piece with fibre F and trivial U, set G=Spin(11).
The invariant part of ordinary sheaf cohomology on Z is

    H^i(Z,E_F)^G = Hom_L(Λ^i V,F).

Here is a justification including the grading issue. The affine
faithfully flat torsor G -> G/(L ⋉ U) has affine iterated fibre
products G times (L ⋉ U)^j. Its descent complex computes sheaf
cohomology (affine descent and vanishing of higher cohomology on
each affine term). In the tautological trivialization, taking left
G-invariants removes the first argument and gives the regular group
cochains of L ⋉ U with values in F. Invariants are exact on rational
G-modules in characteristic zero. One may compute the latter derived
invariants by U then L, since L is reductive: restriction preserves
acyclicity of coinduced modules by the product coordinates on the
semidirect group. For trivial U action the polynomial de Rham
resolution on the vector group U has terms O(U) tensor Λ^i V* tensor F,
coinduced for translations; exactness follows by contracting with
the Euler vector field in positive total degree. Translation
invariants have constant coefficients, hence zero differential.
This gives the formula.

We use the vector orbit, **not** the projective quadric. All twists
contribute; we do not impose dilation invariance. To track the specific
class for M, take dilation p -> s²p acting on cochains by s^n
(n=lambda degree plus theta degree), so D commutes with transport.
Combine it at k with the boost k -> s^(-2)k. Active coordinates have
boost weight +1/2 and radical ones −1/2, hence combined weight 2c.
On sections q has weight −4, so division in the parameter connecting
map adds 4. Each U* adds 2, since the null translations have boost
weight one. The vector class from qS thus has weight 2·2+4+2 = 10,
with this action on sections. The opposite grading reverses its sign.
No weight restriction is needed for depth, even for Y not preserved
by dilations.

No piece has H⁰ invariants. A scalar multiplicity gives W alone,
with H¹ and H² invariants zero and H³ invariants of dimension one
(Λ³V=84). Every nonscalar multiplicity gives nonzero H¹ invariants:
V times 9 contains 44, V times 16 contains 128, V times 36 contains
84. These maps are traceless symmetrization, gamma-traceless projection
and wedge. In particular the vector cocycle in qS can be written

    v -> sum_i e_i tensor STF(e_i tensor v).

Its alternating derivative lands in the lower W and is zero since
Λ²V = 36 does not occur there. It has no invariant primitive.

Take the **first** nonscalar piece in the filtration of S'. The
preceding scalar pieces have zero H² invariants, so its H¹ invariant
lifts. Every following piece has zero H⁰ invariants, so the lift
survives. If all pieces are scalar and S' is nonzero on X*, the
first H³ invariant survives by vanishing of H² invariants on every
subsequent piece. We take invariants of the long exact sequences
using reductivity. This also covers extensions across the double
cone: the individual pieces are closed pushforwards from Z, not an
assumed retraction of the thickening.

## Consequences at the vertex

For i=1,3 the sequence K0 -> Y -> S' identifies H^i(X*,Y)
with H^i(X*,S') since K0 has depth ten. A nonzero class gives
nonzero H_m^(i+1) for every coherent extension across o by the
affine local cohomology sequence. Such a module has depth at most
i+1 and pd at least 10−i, not three. If S'=0 on X*, then Y is
K0 there. Any extension of depth at least two is uniquely recovered
by punctured sections, so it must have the same pd one as K0.
This proves the interval assertion. It applies also to completions
of the indicated modules by faithful flatness.

For S'=S the vector class applies. M has depth at least two by its
kernel description with torsion-free quotient. Hence depth M = 2
and pd M = 9. Since N has depth at least eight, the exact sequence
M -> N -> Ctf gives depth Ctf = 1 and pd Ctf = 10. In particular
the missing section detected by H¹(X*,M) is a failure of Ctf even
to be reflexive at zero, independently of the primitive-minor bound.

[Control](depth.rs) reads the saved family order, constructs W by
the eight opposite weight pairs, and tests the invariant spaces by
B4 characters. The subset relaxation in the [log](depth.log) does
not assert that arbitrary subsets are realizable. Run sh verify-depth.sh.
No new physical probe. The 583 ordinary origin comparator, 256 wave
and 329273 matched-image defect retain their separate meanings.
