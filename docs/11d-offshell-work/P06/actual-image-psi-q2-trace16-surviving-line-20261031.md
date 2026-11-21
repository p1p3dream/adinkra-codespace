# A constrained source line retains the nonnull trace spinors

The full q<=2 gauge-active pure-gauge screen leaves two candidate
directions per constrained-source branch. On the transverse Spin(10)
trace spinors, the only additional source channels that can act are the
q1 alternating theta19 `00001` and q2 gauge-inert theta21 `00001`.
The `01001` and `11001` target representations do not contain a
Spin(10) 16 under the multiplicity-free B5-to-D5 branching, so their
maps vanish on this trace type.

The exact saved trace representatives are `Tperp0` and `Tperp1` at
`p=z`. Relative to the seven pure-gauge source columns, their source
factors are

```
16+: q0 (-1,+10,+10), q1 symmetric 0, q2 active spinor 0,
     q2 30001 (-1,-1);
16-: the negatives of those active factors.
```

The q0 factors follow from the saved decomposition
`z e0=(2G+T0)/11` and `Tperp0=T0-z e0`. The q2 `30001` factors follow
from the exact monogenic projection of `z^2 tensor Tperp_s`: its
`16+` source is minus the projected pure-gauge source and its `16-`
source is plus the opposite gauge source. The two q1/q2 gauge-inert
spinor columns are normalized to their saved L9/L10 source on `16+`;
relative to the opposite pure-gauge payload convention, both have
factor minus one on `16-`. These relations are independent of the
separate theta19 field-to-D reversal sign already applied in the GPU.

For each `C_sigma`, the two active-kernel directions plus the two
inert spinor directions form a four-column trace-source system. The
exact `M_sigma/N_old` rank is **3** on both trace chiralities, leaving
one line. In candidate order
`(active_kernel_1,active_kernel_2,q1_alt_00001,q2_inert_00001)`, its
primitive integer vectors are

```
C_+: (-2602430, 16853, 20485237893120, 52651536537600)
C_-: (395390, -25973, 390011597015040, 840162100377600).
```

The same vectors work on `16+` and `16-`, with all source residual rows
checked exactly. Their `Fhat120` images are nonzero on 360 cells per
chirality. The receipt is
`psi-gauge-active-q2-stream-v1/trace16-source-rank.json`, SHA-256
`7b5fb6c368211181927942c75b64a95ee8b7e42b4f445cb64ab15b84c070b789`.

This is a positive **trace-sector** result at generic nonnull
momentum, after the polynomial Lorentz-equivariance argument. It does
not yet give a full 320-dimensional gravitino bridge: the same source
combination must satisfy `M_sigma/N_old` on both transverse `144`
modules, possibly after adding all admissible `01001` and `11001`
gauge-inert corrections. No generic-null physical128, supercharge
chain-map, or off-shell claim follows.
