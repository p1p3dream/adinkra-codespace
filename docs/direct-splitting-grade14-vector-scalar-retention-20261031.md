# Grade-14 vector-parent scalar retention at the generic null divisor

Date: 2026-10-31. Scope: the split characteristic-zero generic-null DVR, not a global polynomial parent theorem.

## Statement

Let `O` be the established fixed-frame DVR with uniformizer `s=p²`, `p(s)=v1+s w1`. Let `U_O` be the ordinary scalar source, `C_sigma=ker M_sigma intersect ker N_old`, and `Fhat` the saved rank-120 image operator. The normalized 935 intertwiner gives the polynomial degree-14 map

```
L(v,p)=Weyl(iota_935(STF(v p³))) : V tensor U -> U.
```

Define the vector-parent source by the **preimage** constraints

```
C'_L={x in V tensor U_O : L(x) in C_sigma},
I'_L=Fhat L(C'_L)=Fhat(C_sigma intersect im L).
```

For either sign branch, `I'_L` contains an element whose scalar projection maps to a unit multiple of the old primitive scalar image generator `m(s)=Ftilde(s)b`. More precisely, in the active-`Q` Morita multiplicity scalar block, an explicit `O`-integral vector-parent input `X` gives

```
Y(s)=L(s)X in C_sigma,
Y(0)=(99/8)b in the one-dimensional radical-degree-3 scalar line,
Ftilde(s)Y(s)=(99/8+O(s))m(s).
```

The coefficient `99/8` is a unit of `O`. Thus the old primitive scalar line is **not lost** in this constrained vector-parent image. This does not establish a physical socle in the new intrinsic fiber, remove either incoming odd-`16` channel, prove a splitting, or prove off-shell irreducibility.

## Operator and source typing

The saved factorized 935 join identifies the harmonic quartic `H4` with its normalized copy in `Lambda^8(D)`. Its corrected derivative-label action is `rho_D(x)=Lambda^8(C)rho_formal(x)Lambda^8(C)^-1`; the derivative labels carry the dual Spin action `K_D=-Sigma^T`. The map `iota_935`, STF polarization, and Chevalley/Weyl quantization are equivariant. The `D`-left operator has even parity and commutes with every right `Q`. These are algebraic identities, not finite-momentum extrapolations.

The fixed physical transverse axes are `H2,...,H10`, an orthonormal nine-frame. The exact physical-to-canonical screen join is

```
H2,H4,H6,H8 = -(v_i+w_i),       i=2,3,4,5,
H3,H5,H7,H9 = +i(v_i-w_i),
H10          = -z.
```

The [screen-join receipt](../results/direct_splitting_grade14_h_screen_join_20261031/receipt.json) checks the nine 32-by-32 gamma identities and the spinor inverse `SR=2I`. In particular this is the H1760 physical84 triple frame used by the scalar14 invariant tensors. Merely identifying two 84-dimensional spaces would not suffice.

In the Morita multiplicity `K=S_D tensor S_rad tensor S_rad*`, the radical-degree-2 piece is `S_D tensor Lambda²(16)`. The vector `9` occurs once: `Lambda²(16)=36+84`, `S_D=44+84|128`, and only `84 tensor 36 -> 9` survives, via contraction of a three-form with a two-form. The other tensor channels vanish by index parity or symmetric/antisymmetric contraction; the spinor `128` cannot yield the tensor vector. This is a complete fixed-degree statement, not a statement about all grades.

Use the explicit nonzero vector `X_i` in that unique `9`. It couples the physical84 three-form `e_i wedge e_j wedge e_k` to the radical two-form obtained from the **dual** derivative-label spin action. If `Hrad=(C Gamma_w1)|_{D_0,...,D_15}`, the lowered bivector coefficients are `Hrad Sigma_jk`, not `Sigma_jk Hrad^-1`. The latter transforms under the wrong, untransposed spin action. The [sparse source payload](../results/direct_splitting_grade14_hframe_k9n2_dual_20261031/source.json) has nine H-ordered columns, 224 Gaussian-integer coordinates each, no powers of `s` and no denominator. The full 36-generator vector covariance has been independently checked on the corrected source. The source is therefore `O`-integral and remains a vector under the **constant** Spin(9) that fixes `p(s)` for every `s`.

There is one further charge-dual basis bridge between corrected `D` labels and the active Fock generator labels. Set

```
T=C(Gamma_v1+Gamma_w1).
```

It is an involutive signed permutation, preserves the radical/active halves, intertwines `-Sigma^T` with the Fock `+Sigma` action, and preserves both `B_v1` and `B_w1`. The [independent charge-dual receipt](../results/direct_splitting_grade14_charge_dual_independent_audit_20261031/receipt.json) checks all 36,864 Lie-intertwiner entries, both pairings and a sign mutation. Consequently `T` preserves the entire polynomial null-frame Clifford pairing `B(s)`. Apply `T` to **both** `X_i` and the original exterior-eight coefficients of `L`, then perform Weyl reduction. Applying `T` directly to already normal-ordered PBW masks would omit contraction terms and is invalid. The first two untransported coordinates happened to agree with the scalar line; an additional coordinate exposed that false positive. The transported four-coordinate gate below is the corrected calculation.

Contract the orthonormal vector factors:

```
X=sum_(i=2)^10 H_i tensor X_i,
Y(s)=sum_(i=2)^10 L(H_i,p(s)) X_i.
```

The source is a Spin(9) singlet in `V tensor K`. The global polynomial equivariance of `L`, the exact constant screen and the `T` intertwiner imply `Y(s)` is a Spin(9) singlet **over O**, not only after setting `s=0`. The normal-Weyl null term of every transverse `L(H_i)` has one radical generator. Hence `Y(0)` has radical degree `3` because the `X_i` have degree `2`. In the complete scalar14 block, the saved `N` matrix has a one-dimensional `N=3` eigenspace spanned by `b`; there is no `N=1` scalar. Thus `Y(0)=lambda b` for one scalar `lambda`, once the operator/source variance is joined as above.

For the full ordinary source, select any constant active-`Q` Morita vector and tensor it with `X`; `L` commutes with active `Q`, so the multiplicity calculation lifts. The two saved constraints vanish **identically over O** on the complete reduced Spin(9) scalar isotypic lattice. Thus `Y(s) in C_sigma` for both sign branches, giving a legitimate element of `C'_L`. This uses the actual old constraints, not Euler equations as source relations.

## Exact leading coordinate receipt

The [transverse scalar receipt](../results/direct_splitting_grade14_transverse_scalar_charge_dual_20261031/receipt.json) uses the four bound payloads: corrected H-frame source, original exterior-eight coefficient series, exact physical/Fock join, and saved scalar14 tensors. It applies `T` before Weyl reduction and computes the leading `N=3` image through exterior multiplication, followed by exact `W3` quantization. Its two target metrics are handled with `I18/18`; the scalar `b` coordinates are recomputed from the saved physical trilinears, not entered as expected literals.

| Mixed physical coordinate | `Y(0)` | `b` |
|---|---:|---:|
| `(137,44,128)` | `+594` | `+48` |
| `(136,44,129)` | `-594` | `-48` |
| `(136,45,128)` | `-594` | `-48` |
| `(129,127,128)` | `+594` | `+48` |

Each `Y` value is an exact Gaussian-integer numerator `±2,846,638,080` divided by `130*192²=4,792,320`, giving `lambda=594/48=99/8`. The four coordinates cover distinct physical84 positions and signs. A whole source-column sign mutation changes the first numerator to `3,479,224,320` and is detected. The literal `W3` formula was separately replayed against all `560*256` antisymmetrized three-generator Fock actions. A separate exact six-permutation `W3` implementation independently reproduced all four numerators, as recorded alongside the charge-dual audit. The calculation is a small exact CPU gate, not a GPU occupancy or full-matrix claim.

The saved scalar image has `Ftilde(s)b=m(s)` and scalar image lattice `O m(s)`. Since `Y(s)-(99/8)b` is divisible by `s` inside the scalar lattice, `Ftilde(s)Y(s)` differs from `(99/8)m(s)` by an element of `s O m(s)`. Hence its coefficient of `m(s)` is a unit. The class of this element in `I'_L/sI'_L` is nonzero: if it lay in `sI'_L`, its image in `I_sigma` would lie in `sI_sigma`, contradicting the primitive old scalar class.

## Boundary

This proves retention of one **specified old scalar line** in the specified grade-14 vector-parent image over the split generic-null DVR. It does not show that `I'_L=I_sigma`, that the odd-`16` incoming block changes, that outgoing radical/null-rotation preimages belong to `I'_L`, or that the physical `44+84|128` submodule splits. There is no conclusion about a global polynomial parent, real descent, the origin, auxiliary fields or Einstein equations.

The next direct irreducibility gate is the intrinsic incoming odd-`16` action on `I'_L/sI'_L`, including the full permitted source quotient. A nonzero scalar alone cannot decide that head obstruction.
