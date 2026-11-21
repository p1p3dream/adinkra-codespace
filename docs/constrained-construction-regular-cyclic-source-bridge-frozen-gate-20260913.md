# Exact regular cyclic source bridge: frozen gate

This is a new versioned audit. It does not modify any earlier source, result,
or seal. Characteristic zero is fixed throughout.

## Bound matrices and variance

Read the canonical `SQPGATE1` matrices `G_mu`, the charge matrix `C`, and all
55 saved ordinary-theta generators `S_A` from the sealed bounded32 audit.
Write `T` for the vector involution determined by

    G(p)^T = G(Tp),

so `T` fixes `z` and exchanges `v_i` with `w_i`. The frozen identities are

    C^T=-C=C^-1,                 P=C,
    A_source=-S^T,               A_source P=P S,
    gamma_source(p)=-G(p)^T,     gamma_source(p) P=P G(p),
    B_source(p)=G(p)C,           B_formal(p)=C G(p),
    P^T B_source(p) P=B_formal(p).

Both sides use the same physical momentum `p`. No null-ray or vector-frame
swap occurs in this diagram. For any formal row operator `K_formal`, define

    K_source=K_formal C^-1.

Then `K_source P=K_formal`. The producer checks this entrywise on the complete
55-matrix saved family, which is enough because the formula is formal matrix
associativity once `C^-1 C=I` is established.

## Historical momentum bookkeeping

The historical exterior superderivative uses the lower bilinear

    B_old(p_old)=C G(p_old).

The exact transpose identity implies

    G(p)C=-C G(Tp)=C G(-Tp).

Thus the historical variables and the physical source variables are related by

    p_old=-T p,                  B_old(p_old)=B_source(p).

This is bookkeeping inside the bridge, not a physical momentum change. In
particular historical `p_old=z` is the physical point `p=-z`. At that point
the local `extD` implementation is exactly

    D_theta=partial+B_source(-z) theta=partial+C G(z) theta.

The producer must call the actual included historical `extD` device function
and compare all 512 local matrix entries, rather than only restating this
formula.

## Cyclic map and signs

Let `Cl_formal(p)` and `Cl_source(p)` have bilinear forms `B_formal(p)` and
`B_source(p)`. The congruence above gives the Clifford algebra isomorphism

    Lambda(C): g(x) -> d(Cx).

Let `alpha` be total Clifford parity. For the source exterior algebra, let
`Theta_top=theta_0...theta_31` and let `H_source` be the Weyl/Chevalley
top-form map

    H_source(e_i1 wedge ... wedge e_ik)
      =partial_i1 ... partial_ik Theta_top

for increasing indices, with the displayed operator order. Define

    Psi=H_source Lambda(C) alpha.

The elementary identities `partial H=H epsilon` and
`theta H=H iota` imply, with `Q_theta=partial-B_source theta`,

    Q_theta(C e_i) Psi(X)=Psi(-alpha(X) g_i).

This is the saved formal action `Q_i X=-alpha(X)g_i`, including its overall
minus sign. Similarly, for `D_theta=partial+B_source theta`,

    D_theta(C e_i) Psi(X)=-Psi(g_i X).

Therefore every even formal left-Clifford polynomial `F` obeys exactly

    F(D_theta C) Psi(X)=Psi(F(g)X).

No claim is made for an odd `D` polynomial without its displayed minus sign.
The producer checks `Psi`, both odd generator identities, and all ordered
local quadratic products on every one of the 16 complementary two-label
factors. Distinct factors supercommute with the standard Koszul sign, so these
factor identities prove the all-32-label statement without expanding
`2^32` exterior coordinates.

For a sorted formal mask `I`, `k=|I|`, and
`C e_i=c_i e_brev(i)`, the corresponding literal theta mask is `~brev(I)`
with leading coefficient

    (-1)^(sum(I)+k(k+1)/2) product(i in I,c_i).

The pair-factor top order `(0,31,1,30,...,15,16)` has 240 inversions relative
to global order `(0,1,...,31)`. This is even, so factorization adds no global
orientation sign.

## Exact bounded execution

The new payload contains counters only. It binds the old sealed32/source55
payload, the canonical gamma payload, the actual historical `extD` source,
the sealed theta28 witness, this frozen gate, and the written tensor-product
proof. For the witness it must independently transport formal derivative set
`{1,6,7,16}` through `C`, the top-form map, and parity. Integer inputs have
absolute value at most one. Direct matrix products have at most 32 summands,
and the local four-state products have at most four. Signed 64-bit arithmetic
is therefore far beyond the required bound.

Before the four immutable modes, require source review, successful remote
compilation, no live duplicate job, and the shared GPU lock. The four modes
are `memcheck`, `synccheck`, `normal`, and `replay`; reports and payloads must
be identical and sanitizer logs must report zero errors.
