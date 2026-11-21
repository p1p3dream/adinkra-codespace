# Independent audit of the regular cyclic source bridge

Read-only audit of the proposed bridge and its consequences. No GPU job was
launched, no prior artifact was modified, and no new constraint or physical
field map is asserted here.

## 1. Bound inputs and independent matrix replay

The replay used these immutable inputs:

- `results/constrained_construction_charge_dual32_v1/sealed_report.json`,
  SHA256 `3bdae8a7d446be4c9ddc9e77f3e15ec6cbb2972db9a75e74b936d4aea1cd3f9c`.
- `results/constrained_construction_charge_dual32_v1/normal.json.bin`,
  SHA256 `d10f0f88760951c7a9a027794472e9b77c5ea442beb04bbf48d3e86d481d60bb`.
- `results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin`,
  SHA256 `330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b`.

The reviewed final bridge source has SHA256
`71a61b9dbf6983c6b9e70b0220bb833cc7e4be84d32c27cc2b84f4268be5e496`.
Its runner has SHA256
`721d8edc86d0a1b7c938c9774959afdf6d9d6c14b28c429461ea11383f24a7db`.
The reviewed source includes the explicit 64-byte `SQPGATE1` header ABI and
closes the bridge namespace before the global entry point.

An independent CPU decoder replayed the exported integer arrays. It found
zero residuals in all 56,320 entries of

    (-S_A^T) C = C S_A

for all 55 actual saved source matrices, and zero residuals in all 11,264
entries of

    (-G_mu^T) C = C G_mu

for all 11 gamma directions. It also verified

    C^T=-C=C^-1,             C^2=-I,
    B_source(p)=G(p)C,       B_formal(p)=C G(p),
    C^T B_source(p) C=B_formal(p)

entrywise in all 11 directions. Both metric families are symmetric. The
all-55 by all-11 source-gamma covariance and source metric Ward replays each
had zero residuals in 619,520 entries. Thus the same-physical-momentum diagram
is

    formal labels, S, G(p)
             | P=C
             v
    source derivative labels, -S^T, -G(p)^T,

with

    (-S^T)P=PS,              (-G(p)^T)P=P G(p),
    P^T B_source(p)P=B_formal(p).

For any formal row operator, including every row of the saved family,

    K_source=K_formal C^-1,  K_source P=K_formal.

This is not the historical top-composite action. The latter is

    F_hist=-G_z S^T G_z=M S M,       M=C G_z,

and differs from the direct same-named `S` family at 1,120 entries.

## 2. Historical momentum convention

The gamma payload obeys

    G(p)^T=G(Tp),

where `T` fixes `z` and exchanges every `v_i` with `w_i`. Therefore

    B_source(p)=G(p)C=-C G(Tp)=C G(-Tp).

The historical exterior code uses `B_old(p_old)=C G(p_old)`, so its exact
ledger is

    p_old=-T p,               B_old(p_old)=B_source(p).

This does not change the physical momentum in the commuting diagram. It only
translates old coordinates. In particular old `p_old=z` means physical
`p=-z`, and

    B_source(-z)=C G(z).

The reviewed CUDA calls the included historical `extD` function and compares
all 512 local entries with `partial+B_source(-z) theta`. Its argument order,
wedge signs, and complementary-pair coefficient are correct.

## 3. Cyclic map and exact reversal sign

Let `alpha` be total parity and define

    Psi=H_source Lambda(C) alpha,
    H_source(e_I)=partial_I Theta_top

for increasing `I` and the displayed operator order. Direct top-form algebra
gives

    Q_theta(Ce_i) Psi(X)=Psi(-alpha(X)g_i),
    D_theta(Ce_i) Psi(X)=-Psi(g_iX).

The first identity has the saved overall Q sign. Two D signs cancel, so every
even formal left-Clifford polynomial satisfies

    F(D_theta C) Psi=Psi F(g).

The local four-state CUDA matrices implement these identities correctly on
all 16 complementary pairs. The factor-top order

    0,31,1,30,...,15,16

differs from the global order `0,1,...,31` by 240 inversions, which is even.
The graded tensor-product Koszul rule therefore introduces no hidden global
orientation sign.

More explicitly, for a sorted formal mask `I` of degree `k`, write
`c_i=C_(i,31-i)`. The exact leading source coordinate under `Psi` is

    theta mask = complement(bit_reverse(I)),
    sign = (-1)^(sum(I)+k(k+1)/2) product_(i in I) c_i.

All three phases are needed: the exterior reversal from `C`, total parity,
and differentiation of the top form. For a theta mask of degree `n`, the raw
historical duality coefficient differs from `Psi^-1` by
`(-1)^(n(n+1)/2)`. Thus the raw historical bit routines must not be promoted
to a genuine all-degree exterior map after omitting their sorting phases.

## 4. Corrected theta28 coordinate

The sealed witness retains formal derivative set

    I={1,6,7,16}.

The bridge sends it to source derivative set

    C(I)={15,24,25,30}.

The exterior `C` coefficient is `-1`, degree-four parity is `+1`, and both
top differentiation signs are `+1`. Hence the corrected literal coordinate
is

    theta mask 3170861055, coefficient +1/6144.

It contains 15 lower-half and 13 upper-half theta labels, so its physical
null boost is `+1`. The old mask `4294901565`, coefficient `-1/6144`, and
boost `-1` omitted `Lambda(C)`. The prior negative-boost locality obstruction
is therefore withdrawn. The corrected positive boost is only compatible with
polynomial momentum weight. It does not prove polynomiality, remove frame
denominators, establish gauge completion, or establish source-constraint
membership.

## 5. Finite polynomial metric-retention draft

The draft formula is correct after the bridge. For a degree-`d` polynomial
metric insertion at even theta level `n`, put `k=32-n`. At the transverse
screen its physical boost is `d`, while a formal word of radical degree `N`
has boost `N-k/2`. Every nonzero screen term therefore has

    N0=(32-n)/2+d.

Along `p(s)=v1+s w1`, its `s^j` term has `N_j=N0-2j`. Combining its explicit
factor `s^j` with the scalar row valuation `s^((N_j-3)/2)` always gives

    s^((N0-3)/2).

The mixed-word argument is also sound. Each radical Q and each corrected null
rotation is homogeneous of weight one:

    R(s)=t T_N^-1 R(1) T_N,       t^2=s, T_N=t^N.

Products telescope even when radical Q and corrected null rotations are
interspersed, repeated, or contracted. If `r` is the number of these
weight-one letters, while active Q and transverse Spin9 letters have weight
zero, a final degree-`N` term carries

    s^((N0+r-N)/2).

After scalar projection its valuation is `s^((N0+r-3)/2)` whenever the parity
and scalar degree permit a nonzero result. The draft should say explicitly
that `r` counts weight-one letters rather than all letters in the word. This
is a wording correction, not a change to the argument.

The low-`N` inventory is complete:

- `d=0`: `Lambda^0`, `Lambda^2`, `Lambda^4`, and `Lambda^6 S` contain no
  `20000`.
- `d=1`: `V tensor 20000=10000+30000+11000`, dimensions
  `11+275+429=715`; none occurs in the required `Lambda^0`, `Lambda^2`, or
  `Lambda^4 S` inventories.
- `d=2`: `Sym^2 V tensor 20000` has dimensions
  `1+55+2*65+935+1144+2025=4290`. At the allowed top levels its only common
  channel is the scalar `p^a p^b h_ab`, which vanishes on the transverse
  screen.
- `d=3`: a scalar in `Sym^3 V tensor 20000` would require an invariant
  contraction of five vector indices. Neither pairwise metrics nor the
  11-index epsilon can supply it.

Therefore the draft's all-degree stopping conclusion follows once the bridge
receipt is sealed. A positive power of `s` may be nonzero at a non-null point,
but it is not a unit in the null DVR and vanishes in the intrinsic fiber after
the relevant reduction. Setting `s=1` or dividing by `s` would change the
lattice and is not an allowed null-retention argument.

## 6. Earlier unchanged theta16 full-Q exclusion

The corrected bridge does not invalidate the old unchanged transverse44
full-Q exclusion. Its ordinary theta support has eight labels in each half.
Applying bit reversal, half exchange by `C`, and top complementation again
gives formal radical degree `N=8`. Thus its weight law and the established
`s^3` scalar divisibility for every full Q word are unchanged.

The earlier proof's bare `Phi=H alpha` notation is incomplete if its labels
are read literally as the present ordinary source labels. It must be read in
the already transported derivative basis or replaced by
`Psi=H_source Lambda(C) alpha`. Equal `8+8` support makes the omitted half swap
invisible to the `N=8` conclusion. No full-Q exclusion is available for the
new corrected preimage from this argument.

## Boundary

This audit accepts the proposed regular cyclic bridge and the conditional
finite polynomial metric no-go, subject only to the stated `r` wording
clarification. It does not identify a null intrinsic class with a non-null
regular value, alter a sealed v1 payload, or prove a new off-shell theorem.
