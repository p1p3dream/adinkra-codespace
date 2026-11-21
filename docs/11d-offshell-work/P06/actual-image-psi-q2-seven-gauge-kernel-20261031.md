# Two pure-gauge source lines survive the complete q2 active family

The homogeneous q<=2 gravitino source family has seven gauge-active
columns: the three undressed theta17 maps, one q1 symmetric theta19
spinor, one q2 theta21 spinor, and two q2 theta21 `30001` maps. At
`p=z`, exact GPU row streams evaluate `Fhat120`, `M_+`, `M_-`, and
`N_old` on the pure-gauge input `psi=z tensor epsilon` in each Spin(10)
spinor chirality. The source maps have the common grade
`theta degree - 2 momentum degree = 17`.

The two `30001` gauge sources are complete exact Clebsch outputs of
the monogenic projector from `Sym^3 V tensor S32`. Their raw PBW
payloads are each 780 times the projected gauge source in the saved
highest-weight normalization. The opposite chirality is transported by
the exact B5 short-root Weyl action, including the sign from the
`q+1` powers of momentum on a pure-gauge input. The source transport
matches the independently exported opposite `30001` payload bytes.

For either constrained-source branch, the seven-column row ranks by
successive channels are

```
Fhat120:                 2
Fhat120 plus M_sigma:    3
Fhat120 plus M_sigma plus N_old: 5.
```

Thus the pure-gauge necessary system has a **two-dimensional** kernel
for `C_+` and a separate two-dimensional kernel for `C_-`. Its exact
integer bases in column order
`(q0_10001,q0_Omega,q0_L8,q1_L9,q2_L10,q2_30001_1,q2_30001_2)` are
recorded in the rank receipts. The same two basis vectors occur in
both gauge chiralities for each branch. Each basis vector has zero
residual on all 58,730 sparse nonzero-row coordinates per chirality and
branch. The q1 L9 and q2 L10 `Fhat120` vectors are exactly equal on
all 360 cells in both chiralities.

The q2 `30001` columns individually have zero pure-gauge `Fhat120`,
`M_+`, and `M_-` response, but 58,368 nonzero `N_old` cells. Their
additional source directions can cancel the earlier five-column
obstruction. The previous five-column negative result remains valid
only within its five-column subfamily.

Both `30001` columns in both chiralities pass normal, replay,
memcheck, and synccheck runs with byte-identical sparse vectors and
reports, and zero sanitizer errors. The full seal is
`psi-gauge-active-q2-stream-v1/seven-gauge-seal.json`, SHA-256
`91f02a57cdab9af63ed9f9be1dbba67a5b9b55d527e30c807b4ea48fac1c17d5`.

These identities concern **pure-gauge inputs only**. They establish
that the candidate combinations are gauge-descending and satisfy the
source constraints on the gauge orbit. They do not establish that the
same maps land in `C_sigma` on transverse fields, retain the 320 old
gravitino components, commute with supercharges, or give an off-shell
formulation. The transverse 16 and 144 tests are separate gates.
