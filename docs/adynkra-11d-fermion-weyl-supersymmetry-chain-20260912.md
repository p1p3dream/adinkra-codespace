# Fermion-to-Weyl supersymmetry through the complete finite resolutions

September 12, 2026. This constructs one of the four nonzero sector blocks
of the higher A_1 chain map. It does not construct the other three blocks,
the higher closure homotopies, or an off-shell formulation.

## 1. Explicit operators at all ten levels

Fix a supercharge parameter epsilon and define the constant double-form map

```
(M_r Y)_(I|ab)=(epsilon^T C Gamma_ab) Y_I,
```

where I is an ordered r-form index. The gamma and charge-conjugation
matrices are those of the pinned physical component complex. Let H_r be
the Young projector onto E_r, Pi_W the Weyl projector, and Q_3 the
projector removing the metric-square vector from E_3, as in the finite
Weyl resolution.

The complete fermion-to-Weyl chain map is

```
q_0=-2 Pi_W H_2 M_2 on im Pi_2,
q_1=-2 Q_3 H_3 M_3 on im Pi_3,
q_i=-2 H_(i+2) M_(i+2), 2<=i<=9.
```

All coefficients are constant in momentum. The fixed projectors and
bilinear tensor are an explicit factored representation of every map.
The finite fermion and Weyl complexes have the same ten homological
positions, and these formulas cover all of them.

In the total-parity convention of the finite supersymmetry homotopy
bound, the corresponding A_1 block on homological degree i is (-1)^i q_i.
The ordinary chain-map equation used below is d_W q=q d_F.

## 2. Join the normalization to the physical supercharge

For a two-form-spinor Y, put X=M_2 Y and T=X+X with its two form pairs
exchanged. The known graviton descendant uses

```
Omega_ab|cd=2 T_ab|cd+T_ac|bd-T_ad|bc,
Q_FW,0(Y)=-Omega/3.
```

Young projection gives H_2 X=Omega/6. The device constructs 12 H_2 by
the double-form transfer operators and independently compares all
9,150,625 entries with 2 Omega on unrestricted double-form inputs.
The coefficient arrays agree exactly.

When Y is gamma traceless, the earlier complete graviton-descendant
certificate proves Omega is already Weyl. Therefore

```
-2 Pi_W H_2 M_2 Y=-Omega/3,
```

which is precisely the recorded parameter-level supersymmetry block,
not an arbitrary rescaling of a new intertwiner. The old polynomial
physical field identity supplies the augmentation compatibility.

## 3. Two complete constant descent identities

Let t denote gamma exterior multiplication. The two identities needed
to descend through the modified fermion terms are

```
Pi_W H_2 M_2 t=0 on V tensor S,
Q_3 H_3 M_3 t^3=0 on S.
```

These are finite constant matrices. The device checks every column,
including every parameter-spinor and every supercharge-spinor index:

* The first identity has 11*32*32=11264 input columns. It constructs
  t chi, applies the actual C Gamma_(2) bilinear, and performs the full
  Young and Weyl projections. Every output tensor coefficient vanishes.
* The second has 32*32=1024 input columns. It constructs all 165
  components of t^3 xi with their factor six, applies C Gamma_(2),
  Young-projects, and removes the metric-square vector. Again every
  output coefficient vanishes.

The sparse tensors retain all possible output basis keys. Capacity and
coefficient bounds are enforced, and no rows are selected by a preferred
momentum or a physical-polarization slice. These are full characteristic-zero
constant identities, not sampled rank tests.

The gamma-trace complement of Pi_2 is im t, and the complement of Pi_3
is im t^3. Consequently the first map factors through the complete
gamma-traceless two-form-spinor quotient, and the second factors through
the complete gamma-cube quotient used at the next resolution level.

There is also a representation-theoretic explanation: the gamma-cube
composition has source S tensor S, whose Clifford bilinears are ordinary
forms of degrees zero through five. Among the E_3 summands only the
vector can occur, and Q_3 removes it. The bottom gamma-trace composition
has source V tensor S tensor S, which contains form and hook channels
but no Weyl (2,2) channel. The complete coefficient checks above establish
the identities without relying on these inventory observations alone.

## 4. Propagation through every polynomial degree and chain level

First-factor contraction commutes with M_r, since the Clifford bilinear
acts only on the spinor and the second exterior factor. Also, H_r differs
from the identity by an image of the Young transfer F. Contraction
preserves that image, so

```
H_(r-1) delta_x H_r M_r=H_(r-1) M_(r-1) delta_x.
```

This proves d_W q_i=q_(i-1)d_F for every unmodified level i>=3.

At i=2, the right side includes Pi_3 before M_3. Removing Pi_3 only adds
an image of t^3, which Q_3 H_3 M_3 annihilates by section 3. Thus the
same identity holds at i=2.

At i=1, the Weyl differential first differentiates a Q_3-projected
double form. Its omitted G^2 V term is killed after differentiation
and Weyl projection, by the complete Weyl-resolution proof. The right
side includes Pi_2 before M_2; removing Pi_2 adds an image of t, which
the first descent identity in section 3 annihilates. This proves the
remaining chain-map equation.

The augmentation compatibility is the existing physical F-to-W
supersymmetry identity joined in section 2. Hence the displayed formulas
are a chain map on the complete finite complexes, globally over T.
The argument does not require evaluating a new differential at each
higher momentum grade.

## 5. Certificate and scope

The device exports the pinned C Gamma_(2) bilinears and the complete
Young-normalization matrix in the `FWCHAIN1` payload. Source and prior
projector hashes supply the remaining operator factors. In addition to
the full input coverage above, two deliberate changes give nonzero
residuals:

* changing the cleared Weyl trace coefficient by one changes 82720
  output coefficients in the first descent test;
* changing the cleared metric-square-vector removal coefficient by one
  changes 15840 coefficients in the second test.

The largest sparse support observed is 377 and the largest intermediate
coefficient magnitude is 25920. All numerical algebra runs on the GPU;
the sparse bookkeeping is thread local and merged only once per input
column. No dense spinor tensor matrix is needed for these descent tests.

The runner binds the incoming 69-suite snapshot, pinned physical basis,
all source dependencies, full memcheck and synccheck, and identical
ordinary JSON and binary replays. The global propagation proof is
section 4, not a claim that the numerical program independently expands
every chain-level matrix product.

This completes the ten constant F-to-W block positions of A_1. The
remaining G-to-F, F-to-G and W-to-F chain-map blocks, followed by A_2,
A_3 and A_4, are separate unfinished computations. The target remains
the on-shell physical module. No full off-shell irreducibility claim
follows from this one completed chain-map block.
