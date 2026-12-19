# A complete undressed theta-27 fermionic extension obstruction

September 12, 2026.

## Result and precise boundary

The fixed scalar comparison's undifferentiated theta-27 fermionic curvature
has no ambient polynomial extension. This does not exclude a differentiated
target. The next bounded problem is one derivative of this same block.

As before, the constrained map itself remains valid. No off-shell or
all-parent nonexistence theorem is claimed.

## 1. Complete coefficient space

The source is Lambda^5 S, of dimension 201,376. Physical gravitino curl
lies in the gamma-traceless two-form-spinor representation of dimension
1,408. Any putative extension can be projected into that representation
without changing its physical restriction. Momentum degree is two.

The exact GPU Weyl-character calculation gives five degree-two channels.
There is one degree-zero 1,408 channel, whose p-squared multiple vanishes
on the null cone. Thus the relevant ambient space has dimension FOUR.

The source decomposes with multiplicity one into dimensions

```
32, 1408, 10240, 24960, 3520, 28512, 91520, 4224, 36960.
```

The corresponding Dynkin labels are

```
00001, 01001, 11001, 02001, 00101,
10101, 01101, 00003, 10003.
```

All 201,376 source weights and 13,290,816 symmetric-vector-square product
weights are counted. Every B5 Weyl element is used in each multiplicity
extraction, and the full histograms are checked for Weyl reflection
invariance. Dimension and unsigned-sum controls pass.

This uses the same Weyl character formula as the theta-28 inventory;
see [MIT Lecture 26](https://ocw.mit.edu/courses/18-745-lie-groups-and-lie-algebras-i-fall-2020/mit18_745_f20_lec26.pdf).

## 2. Construct and test the whole four-dimensional span

The available theta-28 tensors supply five covariant candidates:

1. Apply the R part of six times the curvature supercharge to PA.
2. Apply that R part to PB.
3. Apply the flux part to O0.
4. Apply the flux part to O2.
5. Apply the flux part to O4.

PA,PB are the two projected Weyl numerators from the theta-28 Weyl proof;
O0,O2,O4 are the three differentiated-four-form tensors from its companion
proof. Fully alternate over which of the five spinor inputs is used as
the supercharge parameter, and apply the 90-times gamma-trace projector.
All five candidates are homogeneous, Lorentz-covariant ambient operators.

Divide their integer coefficient arrays by their device-computed common
factors

```
27216000, 32400, 60, 60, 60.
```

This only changes column normalization. The normalized operators have
full-ambient rank four at all three primes, matching the character upper
bound. They therefore span the COMPLETE coefficient space, not merely
five convenient guesses.

## 3. The required target and source coverage

At the pinned null momentum, 167,888 spinor-five tuples contain at least
two radical coordinates. Choose two radical positions and alternate the
remaining three active-charge positions. The established theta-28 target
is T12=12 F_C on each remaining spinor quadruple. Applying the numerator
six Q_curv and summing the three active positions yields

```
T216 = 216 F_C on the spinor-five source.
```

This follows from normalized three-charge antisymmetrization: the three
terms acting on the normalized two-charge word give three times the
normalized three-charge word. Additional radical factors give zero as
required by the existing J^3 gauge relation.

The target is constructed from the original theta-28 physical target
arrays, not by declaring one of the ambient candidates to be correct.
The device checks P90 T216=90 T216 everywhere.

All 55 two-form rows and all 201,376 spinor-five inputs are assembled.
Each coefficient has one possible output-spinor index, determined by
verified signed-gamma support. The complete flux tensor and P90 tables
are separately checked for that support before restricted lookup. Thus
the constrained test covers all 295,482,880 ambient curl component entries,
including certified structural zeros outside the stored output spinor.

## 4. Exact nonzero-minor certificate

The ranks at each of three primes are

| Matrix | Rank |
|---|---:|
| Five candidates on the full ambient source | 4 |
| Five candidates on the constrained source | 4 |
| Constrained candidates plus T216 | 5 |
| Control: replace T216 by candidate zero | 4 |

The final suite accumulates exact signed-integer Gram matrices, rather
than merely keeping modular running sums. Every normalized coefficient
is bounded by 65,536 before multiplication, which bounds each entire
Gram entry below int64 overflow. The observed candidate maxima are
420, 60, 32, 420, and 428.

Delete column zero from the six-column augmented Gram matrix. The exported
five-by-five principal minor has determinant

```
832220027 modulo 1000000007,
```

which is nonzero. Hence the characteristic-zero augmented coefficient
matrix has rank at least five. The complete ambient coefficient space
has dimension four, so the required target is not its restriction.
The two additional prime checks give the same ranks. The solvable-target
control confirms that appending a target does not automatically raise rank.

No rational fit inferred from Gram equations is accepted as an identity.
The exploratory inconsistent fit produced nonzero residuals and was
replaced by this direct rank/minor obstruction certificate.

## 5. Why this excludes polynomial extensions in the stated problem

The constrained comparison at this pure theta level is homogeneous of
momentum degree two. Decomposing a proposed polynomial matrix by momentum
degree isolates a degree-two preimage. The homogeneous null-cone relation
removes precisely the p-squared times degree-zero channel counted above.

The restriction map is Spin-equivariant between finite-dimensional
coefficient spaces. Reductivity in characteristic zero gives a covariant
preimage of a covariant target whenever any preimage exists. Therefore
noncovariant polynomial matrices and derivative mixing with other theta
levels cannot evade this isolated-block obstruction.

This is a second undifferentiated block obstruction, not a reason to
abandon the separately specified differentiated target. An exploratory
one-derivative character inventory has fourteen channels; it is not yet
a sealed construction or obstruction.

## Receipts and exports

- `results/scalar_theta27_character_inventory_v1`
- `results/scalar_theta27_ambient_obstruction_v1`
- `results/scalar_theta27_input_exports_v1`

The two mathematical suites pass full custom-kernel memcheck and racecheck,
ordinary exact replays, and provenance checks. The input export checks
replay the prior formulas and compare their source catalogs byte for byte;
they are not counted as an extra mathematical result. The obstruction
payload `TH27OBS1` includes exact Gram entries and the modular minor.
