# Theta-28 obstructs the fixed scalar map's ambient polynomial extension

September 12, 2026.

## Result and scope

The fixed constrained scalar curvature comparison F_C does not extend to a
polynomial matrix on the entire unconstrained scalar component module U.
The obstruction is already in the theta-28 four-form curvature block.
It does not require ambient supersymmetry intertwining.

This leaves the polynomial map on the constrained module C intact. It does
not exclude rational ambient extensions, a different scalar comparison,
other parent representations, auxiliary target fields, or off-shell
formulations. It is not an irreducibility theorem.

## 1. A complete finite operator space

Use complementary spinor-four coordinates at theta 28:

```
v0 wedge v1 wedge v2 wedge v3
  -> partial_v0 partial_v1 partial_v2 partial_v3 omega.
```

The four-form part of F_C at this level is homogeneous of momentum degree
one. Consequently its covariant ambient extensions would lie in

```
Hom_Spin(11)(V tensor Lambda^4 S, Lambda^4 V).
```

The exact character calculation gives dimension ONE. The eight summands
of Lambda^4 S, each with multiplicity one, are

| Dynkin label | Dimension |
|---|---:|
| 00000 | 1 |
| 00100 | 165 |
| 00010 | 330 |
| 02000 | 1144 |
| 10002 | 4290 |
| 01100 | 5005 |
| 00200 | 7865 |
| 01002 | 17160 |

Their dimensions sum to 35,960. Independently, the GPU enumerates every
weight of V tensor Lambda^4 S and extracts the four-form multiplicity
using the signed B5 Weyl sum. The character histograms have dimensions
35,960, 395,560, and 2,373,360 for exterior source, vector times source,
and symmetric-vector-square times source respectively. Simple Weyl
reflection invariance is checked for all histogram bins.

For another interpretation, V tensor Lambda^4 V decomposes into the
three-form 165, five-form 462, and hook 3003. Only the three-form occurs
in Lambda^4 S, and it occurs once.

The signed coefficient formula is

```
mult(lambda) = sum_w det(w) weight_mult(lambda + rho - w rho).
```

It follows from the Weyl character and denominator formulas. See
[MIT Lie Groups and Lie Algebras I, Lecture 26](https://ocw.mit.edu/courses/18-745-lie-groups-and-lie-algebras-i-fall-2020/mit18_745_f20_lec26.pdf).
The source weights have coordinates between -2 and 2, so the enumerated
dominant weights exhaust the possible source summands. All 3,840 Weyl
elements are included. This is a map-space completeness argument for this
specific homogeneous block, not just a dimension tally.

## 2. The unique candidate and its restriction

A nonzero generator of that one-dimensional space is

```
B(p;v0,v1,v2,v3) = p wedge A3(v0,v1,v2,v3),

A3 = C01 H23 - C02 H13 + C03 H12
   + C12 H03 - C13 H02 + C23 H01,
H_ij = vi^T C Gamma_3 vj.
```

All gamma indices here are lower indices in the pinned component basis.
The normalization is immaterial because every candidate is a scalar
multiple of B.

At p=(1,1,0,...,0), the radical has sixteen coordinate-unit basis vectors.
The theta-28 constrained fibre is spanned by the 25,180 spinor quadruples
containing at least two radical coordinates. The dense test covers all
330 four-form outputs on every such quadruple: 8,309,400 entries, without
XOR support compression.

For a source a wedge b wedge r wedge s, the target is constructed as

```
T12 = Q_curv(a) T6(b;r,s) - Q_curv(b) T6(a;r,s),
T6(a;r,s) = 6 Q_curv(a) m(r,s).
```

The oriented target is twelve times F_C on that source. Antisymmetrizing
the two active charges cancels their translation contraction. T6 is the
sealed theta-29 seed descendant, not the proposed ambient theta-29 map.
The bosonic action is the already established curvature rule
`QG = -(C Gamma_2) wedge Ccurl`.

## 3. A two-entry obstruction

All indices below are zero-based in the exported Majorana basis. Both
entries use four-form component (0,2,3,4).

| Spinor-four source | B | T12 |
|---|---:|---:|
| (0,1,16,24) | 1 | 12 |
| (0,1,18,26) | 0 | -12 |

Thus

```
det [[1,12],[0,-12]] = -12 != 0.
```

No scalar multiple of B reproduces T12. In particular, the second entry
alone exhibits a source on which the entire allowed operator space is
zero while the required target is nonzero.

Both entries are replayed independently using raw dense gamma matrices.
The independent candidate uses a 24-permutation spinor antisymmetrization
rather than the six-term formula. The independent target enumerates the
six gamma-pair/curl partitions directly. Both replays agree exactly.
Across the dense restriction, 111,104 cross-multiplication residuals are
nonzero. Maximum absolute candidate and target coefficients are 1 and 48.
All determinants use int64 arithmetic.

## 4. Why higher degree or noncovariant matrices cannot rescue this map

Work over the characteristic-zero null-cone ring R=k[p]/(p squared).
The constrained module is graded, and pure theta-28 polynomial radical
sections are homogeneous under momentum scaling. The required four-form
map scales with one additional momentum power. Decompose any proposed
polynomial ambient matrix into its momentum-homogeneous parts and restrict
to this pure theta level. Equality at all nonzero scalar multiples of p
forces its degree-one part to agree with F_C there. Other degrees cannot
cancel this coefficient. The homogeneous null-cone relation does not
change this separation, and has no degree-one part.

The degree-one ambient operator space is finite dimensional. Restriction
to the constrained source is Spin-equivariant. Since Spin(11) is reductive
in characteristic zero, a covariant target in the image of restriction
has a covariant preimage. Equivalently one can average a hypothetical
complexified preimage over the compact real form. Thus a noncovariant
polynomial matrix would imply a covariant degree-one candidate, already
excluded by the nonzero minor.

This argument also permits derivative mixing between theta levels:
restriction to a pure theta-28 input isolates this matrix block.

## 5. Stopping rule and receipts

Do not continue computing theta-27 through theta-14 ambient blocks for
this fixed extension problem. The theta-28 obstruction already excludes
the full ambient matrix. The successful theta-30 and theta-29 blocks
remain valid individual constructions.

Receipts:

- `results/scalar_theta28_character_inventory_v1`
- `results/scalar_theta28_ambient_obstruction_v1`

Both suites pass full custom-kernel memcheck and racecheck, two ordinary
exact replays, and source/artifact/binary provenance checks. Coefficient
arithmetic and character calculations run on the GPU; the host handles
compilation, orchestration, serialization, and provenance hashing.
