# Exactness of the bounded vector-parent leading complex

## Statement

Over rational Chevalley coefficients, with complexification permitted,
consider the following fixed zero-spacetime-momentum operator spaces for
an unconstrained vector-valued scalar superfield:

    C1 = Hom_B5((10001), V tensor Lambda^15 S),       dimension6
    C2 = Hom_B5((11000)+(10002), V tensor Lambda^16 S), dimension17
    C3 = Hom_B5((11001)+(10003), V tensor Lambda^17 S), dimension34.

The Hom notation uses embedded highest vectors. Adjoint projections give
the corresponding operator convention, as explained in the Y-Cartan
kernel document. Let B:C1->C2 be the projected one-spinor redefinition
map and F:C2->C3 the projected first Bianchi map in the explicit relative
normalization defined below. Then

    F B = 0,
    rank B = 5,
    rank F = 12,
    ker F = im B,
    H(C2) = 0.

This is exactness of this finite leading complex, not an unrestricted
nonexistence theorem. It neither proves superfield irreducibility nor
rules out ordinary supergravity, constrained parents, other engineering
degrees, nonzero-momentum completions or nonlinear physical deformations.
The numerical conversion to Cartesian gamma-matrix conventions remains
outside this certificate.

## Definitions of the maps

Let w denote exterior multiplication of the free spinor. The highest
spinor is e0. Write J_X and J_Y for the unique non-Cartan highest
couplings

    J_X: (11000) -> S tensor (10001),
    J_Y: (11001) -> S tensor (10002).

Their primitive PBW plans are constructed and independently checked in
faithful exterior representations. They are then applied to the actual
vector-parent source maps, with full natural raising checks after replay.
For h in C1 define

    B_X(h) = w (id_S tensor h) J_X,
    B_Y(h) = e0 wedge h.

On the middle space use

    F(x,y) = ( e0 wedge y,
               e0 wedge x + w (id_S tensor y) J_Y ).

All expressions denote the corresponding highest vectors of equivariant
maps. Testing those vectors in the full natural ambient checks the whole
irreducible target map, not one arbitrary component or momentum sample.

The exact chain calculation gives, for every one of the six source maps,

    w (id_S tensor B_Y(h)) J_Y = -5 e0 wedge B_X(h).

Thus the normalized incoming map used here is

    B(h) = (5 B_X(h), B_Y(h)).

The coefficient5 was recovered on device from a nonzero composition
entry and checked against every row of every source composition. It is
not the factor7 of a different Cartesian convention. That external
conversion has not been claimed. Nonzero changes of the X, Y and target
Clebsch normalizations transport the complex by invertible coordinate
changes and do not alter exactness.

## Proof of the ranks and exactness

1. The existing tensor inventory gives the displayed dimensions.
   The thirteen Y and four X highest vectors are independently certified
   and linearly independent, hence exhaust C2. The six C1 vectors are
   likewise independently certified and have exact rank6.

2. The first, Y-only Cartan block has rank8 and nullity5. Five explicit
   primitive kernel vectors are checked against all265828 applicable
   natural rows. Three modular Gram ranks give a rank lower bound;
   the independent exact kernel vectors give the matching upper bound.

3. Restricting the second block to these five Y survivors and all four X
   directions gives a nine-column matrix of rank4 and nullity5.
   Five independent exact kernel vectors pass5508810 row checks.
   Therefore F has total rank8+4=12 and kernel dimension5.

4. B_Y has exact rank5: its six input vectors have rank6 and their
   exterior images have rank5, with the single exact kernel vector
   corresponding to the second00001 source copy. The1222472 applicable
   source rows are checked against that exact kernel. This is an actual
   image-rank calculation, not an inference from character counts.

5. The first component of F B vanishes identically by e0 wedge e0=0.
   The second vanishes by the explicitly checked relative composition
   above:6610572 exact row/source checks. A reversed-sign control fails
   on2589122 entries. Hence im B is contained in ker F.

6. Since B_Y has rank5, B has rank at least5. Since ker F has dimension5
   and contains im B, B has rank at most5. Thus rank B=5 and im B=ker F.

All rank upper bounds use exact kernel witnesses, not three-prime
agreement alone. Gram and final dot products use signed128 arithmetic
where signed64 is insufficient, with explicit input/tile bounds.
Coefficient arithmetic, reconstruction, lowering and residual checks run
on device. Host work is file IO, launch metadata, compilation and hashing.

## Evidence

Every producer passed full memcheck, full synccheck and two ordinary runs.
All resulting payloads agree within each four-mode family, and source,
executable and input hashes were fixed before and after execution.

Key payload SHA256 values:

    first Y kernel:
    e7457df015d13c48599e4952e2e5224484eb0e1bdf5d9949cf448905a5e44e5b
    mixed kernel:
    dff83fb614ab38061f17bb176f1b1abf9cd1be42b50bac37720a894cfab89233
    redefinition Y rank:
    7331fc2e0668ebd81a9298fb43d54e8eccb010082f37c8fcdb49545db7888e5a
    full relative chain:
    e0efe94aa0eede3b0e0b0dc75d7166c2cd2ce1d1d4671f5d016ec00c19073299

The bundle report binds all supporting family receipts and artifacts.
It is separate from the earlier84-suite main sealed index.

## Relation to the geometric problem

The representation sequence and its projected nilpotent differential
are described in equation2.11; equation3.2 specifies the vielbein
redefinition. This supplies the geometric motivation for the bounded
complex, not a replacement for its computed maps and ranks.
[CGNT sections2.4 and3](https://arxiv.org/pdf/hep-th/0409107).

The result closes this leading-symbol quotient. A claimed theorem about
physical Cartesian operators still needs the explicit convention join.
A claim about full local operators must include the allowed momentum
terms and justify the finite filtration or stopping bound. No such
extension is inferred merely because the leading quotient vanishes.
