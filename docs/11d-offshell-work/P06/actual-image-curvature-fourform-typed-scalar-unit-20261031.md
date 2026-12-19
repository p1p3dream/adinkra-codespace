**Corrected v2, independently audited:** The first typed beta projection added active partners to pure radical words and is invalid. V2 keeps the actual active mask and recovers a nonzero intrinsic scalar unit. The [independent audit](actual-image-curvature-fourform-typed-unit-independent-audit.json), SHA-256 `53f88747842c3d59dc4dd297beb0872b09cda4e0706333d5f210879260849f98`, checks the corrected 519,680 word actions and limits the claim to a fixed-frame scalar Morita anchor.

# Typed four-form scalar-line anchor at the null frame

The old physical curvature module has a minimal four-form parameter
space `330`. This bounded comparison tests one highest parameter at
`p=v1` against the primitive scalar line of the rank-120 image. It
finds a **nonzero unit scalar coefficient after radical exterior
operations**. It does not construct a global map from the curvature
module to the physical selector kernel.

## Index adapter

Use the established constant four-form duality

```
B_(I;ij) = (C Gamma_lowerI)_(ij),
Z_(I;ij) = (Gamma_upperI C^-1)_(ij),
sum_(i<j) B_(J;ij) Z_(I;ij) = -16 delta_JI.
```

For the upper-index highest parameter
`A=v1 wedge v2 wedge v3 wedge v4`, its lower coordinate argument in
`Z` is metric-dual. In the pinned null basis
`g(v_i,w_j)=delta_ij/2`, so `Gamma_upper(v_i)=2 Gamma_lower(w_i)`.
The exact gamma arrays give only one nonzero independent bivector
entry in each tensor:

```
B_(I;30,31) = +1,
Z_(I;30,31) = -16.
```

The complete `B.Z` sum is exactly `-16`. Zeroing that one entry
changes the sum to zero. In contrast, the earlier formal
`Gamma_[v1 v2 v3 v4] C^-1` test gave `D0 wedge D1` and used the wrong
index assignment for this physical parameter. Its numerical zero is
retained only as a superseded variance diagnostic.

## Exact scalar-row screen

The typed theta30 source is `-16 D30 wedge D31`, with radical degree
`N=0`. Wedging once with the invariant `L` gives the unique theta28
four-form copy with 14 terms at `N=1`. The complete scalar beta
covector is the archived 143,360-entry operator indexed by all 560
radical triples and all 256 active Fock states. Its construction,
normalization, and independent association replay passed; the
historical Weyl preflight failed a separate external physical-line
test, not this beta operator.

Every radical exterior pair acting on the full theta28 source was
assembled with exact sorting signs, then contracted against all 256
active states. The beta index records the three radical factors
separately; its Fock word contains **only the actual active factors**.
An earlier replay incorrectly reflected every radical into the active
word, inventing partners for the pure radical insertions. That v1
receipt is invalid and retained only for audit history. With this
correction, 98 of 120 radical pairs give a nonzero complete scalar-row
vector. The first is `(0,3)`, whose first nonzero component is
`(j=80, value=-32)`. Similarly, three radical exterior generators
acting on theta30 give 146 nonzero cases out of 560 triples; the
first triple mask `32833` has `(j=128, value=-32)`. The two
independent Fock word implementations agree on all 519,680 tested
actions. These are full 256-component row contractions, not sampled
output cells.

The primitive scalar-image row starts at `N=3`. Therefore a nonzero
constant `N=3` beta coefficient is a unit relative to its intrinsic
`O`-lattice generator, not a pointwise `Fhat mod s` artifact. The
scalar source isotypic lattice `U_1` is contained in both
`C_sigma` branches over `O`. Thus applying the frame-local complete
scalar source projector to this nonzero overlap gives a constrained
representative with the same unit scalar class. This last statement
uses the proven isotypic-lattice theorem; it does **not** assert the
unprojected theta28 or theta30 source lies in `C_sigma`.

Receipt:
`actual-image-curvature-fourform-typed-scalar-unit-v2.json`,
SHA-256 `6394f42215cf5b9e6540de32984769c6a350db98ec9c328d359398649c4ca734`.

## Raw-source constraint test

The two unprojected homogeneous source maps were then tested against
both actual source-constraint branches. At nonnull `p=z`, the chosen
`A` lies in the transverse irreducible `Spin(10)` four-form `210`.
In the exact Fock block with active-state degree shift `+2` and
weight shift `(2,2,2,2,0)`, the theta30 raw source has 24,128
nonzero `N_old` residual cells,
first cell `10607=-33280`; theta28 also has 24,128 in that block, first cell
`10607=-199680`. Both `M_+` and `M_-` residuals vanish **in that block**.
Four GPU modes agree byte for byte over its 1,312,584 cells, both sanitizers report
zero errors, and changing one theta28 source coefficient changes the
first `N_old` value to `-197600`.

This nonnull witness also excludes raw membership over the fixed
split null DVR. Along `p(s)=v1+s w1`, `p(s)^2=s`, the transverse
projection of `v1` is `(v1-s w1)/2`, so the fixed `A` has a nonzero
transverse `210` component over the fraction field. A nonzero
`Spin(10)`-equivariant map from irreducible `210` is injective.
The longitudinal `120` is inequivalent and cannot cancel its image.
Thus neither raw theta30 nor raw theta28 source map lies in
`C_+` or `C_-` over this DVR. This does not affect the separate
scalar-isotypic projected representative, which is in both branches.

Raw-membership seal:
`curvature-fourform-raw-membership-v1/seal.json`,
SHA-256 `81900acdc1d8867f35a011b0fa86598c90daf41bea04f8652aa40c8f61bb408a`.

The result is a fixed-frame scalar anchor plus a raw-source failure.
The next constructive gate is a constrained correction preserving the
unit scalar, followed by a polynomial/global projector and the old
curvature-generator relations. Compatible `1408` and `1144` maps
remain unbuilt. No off-shell closure or action follows.
