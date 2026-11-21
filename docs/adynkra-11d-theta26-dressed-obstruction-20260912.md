# Theta 26 obstructs a one-derivative ambient comparison

September 12, 2026. Character, operator-export, and obstruction suites
passed full memory/race checks and exact ordinary replays.

## Statement and boundary

The fixed scalar comparison has no ambient polynomial extension to
`p tensor F_C` at theta 26. A complete obstruction occurs already in
the 3,003-dimensional irreducible component of the differentiated
four-form target. Finding every channel in the other target components
is unnecessary for this negative conclusion.

The bounded dressing problem therefore has

```
2 <= minimum all-level dressing degree <= 16.
```

The successful one-derivative formulas through theta 27 remain valid.
They cannot be extended through theta 26 at that same dressing degree.
The constrained comparison, its gauge kernel, its physical quotient,
and the factored degree-sixteen construction are unaffected. This is
not a nonexistence theorem for other parents or an off-shell formulation.

## 1. A complete six-channel sector

The theta-26 source is `Lambda^6 S`, of dimension 906,192. It has eighteen
distinct Lorentz irreps and nineteen copies; the 17,160-dimensional irrep
occurs twice. The full exact source character is checked by dimension
and Weyl reflection invariance, not inferred from multiplicity guesses.

The differentiated four-form target decomposes as

```
V tensor Lambda^4 V = 165 + 462 + 3003.
```

The exact homogeneous coefficient counts are

| Target | Degree three | p-squared times degree one | Null-cone class |
|---|---:|---:|---:|
| 165 | 2 | 1 | 1 |
| 462 | 4 | 2 | 2 |
| 3003 | 9 | 3 | 6 |

Thus the relevant 3,003 sector has exactly SIX ambient channels.
Multiplication by p squared is injective in the polynomial coefficient
ring before quotienting, and characteristic-zero reductivity preserves
this subtraction on equivariant Hom spaces. It is a statement about
this explicit homogeneous class, not an unrestricted regularity theorem.

The device counts all source weights and their symmetric momentum
products through degree four, uses all 3,840 signed B5 Weyl elements,
and checks the full weight histograms for simple-Weyl invariance.
Unsigned-sum mutations and reverse tensor-product inventories pass.
The latter independently give nine differentiated-four-form channels.
The separately recorded differentiated Weyl target has seven channels;
no further search in it is needed to close the one-derivative problem.

The character extraction uses the Weyl character formula described in
[MIT Lecture 26](https://ocw.mit.edu/courses/18-745-lie-groups-and-lie-algebras-i-fall-2020/mit18_745_f20_lec26.pdf).

## 2. Candidate definitions

Let A0 through A4 be the five primitive theta-27 fermionic candidates
from `adynkra-11d-theta27-ambient-obstruction-20260912.md`.
Apply the four-form part of the curvature supercharge and alternate over
the six source spinors. Divide the resulting full ambient integer
columns by

```
12, 6, 24, 12, 12
```

respectively. Call the resulting degree-two four-form operators U0
through U4. Only U0, U1, and U2 are needed for the final witness.
The additional direct candidate and unsuccessful exploratory families
are not required for its conclusion.

For a spinor matrix M, D(M) is its induced derivation on `Lambda^6 S`.
With lower Clifford indices and metric `diag(-1,+1,...,+1)`, define

```
E_e = D(Gamma_e) D(slash(p)),
L_e = sum_(a<b) eta_aa eta_bb
      D(sum_q p^q Gamma_(e q a b)) D(Gamma_(a b)),
S = sum_(a<b) eta_aa eta_bb D(Gamma_(a b)) D(Gamma_(a b)).
```

S is a constant multiple of the source Spin Casimir, hence invariant.
Composition acts right to left on source inputs. The six ambient
operators used are

```
p_e U0, p_e U1, p_e U2, U0 E_e, U0 L_e, U0 E_e S.
```

Every operator is covariant and homogeneous of momentum degree three.
The source Casimir is important: the initial constructions had only
five of the six 3,003-sector channels. It supplies the missing direction.

## 3. Project into the complete sector

Let T be twice the mixed Lorentz Casimir on `V tensor Lambda^4 V` in
the conventions of the device tensor action. Its eigenvalues are

```
3003: -2,   462: 8,   165: 14.
```

Consequently

```
P = (T - 8)(T - 14) = 160 Pi_3003.
```

The device verifies `T^3 - 20 T^2 + 68 T + 224 = 0` on the constructed
vectors and uses the explicit tensor generator action, including metric
and antisymmetry signs. Apply P to each of the six candidates and to
the required target. The normalization factor 160 is irrelevant to
existence of a preimage.

## 4. Independently construct the required target

The upstream physical target is `T216=216 F_C` on source quints.
For each source sextuple, choose two radical positions and alternate
Q_G over the four remaining positions. This gives

```
T864 = 864 F_C.
```

The four-term factor follows from normalized antisymmetrization of the
four active supercharges. Sextuples with additional radical factors
remain included and obey the previously established gauge relations.
The target is built from the upstream physical target, not fitted from
the U candidates. The required differentiated target is `p_e T864`.

The operator export constructs all 906,192 source sextuples; 828,296
contain at least two radical coordinates. Signed Clifford support is
checked before compressed lookup. Exported operators, source catalogs,
and targets agree in all ordinary and sanitizer replays.

## 5. Compact exact obstruction

The final witness uses 128 deterministic source sextuples,

```
index(i) = (7919 i + 17) mod 906192,  0 <= i < 128.
```

Of these, 118 are constrained inputs. All eleven derivative indices and
all 330 four-form rows are included. This is a selected-source negative
witness, NOT a claim that every constrained source column was checked.
A global map would have to satisfy these selected columns as well.

The six projected candidate columns are divided by their exact sampled
GCDs

```
16, 16, 160, 640, 640, 5120.
```

The projected target is divided by 276,480. These are harmless nonzero
constant rational rescalings of global operators. No claim that these
sampled GCDs divide every unseen global coefficient is needed.

The normalized maxima are

```
510, 400, 3, 208, 1244, 6096; target 4.
```

Exact signed-int64 Gram matrices give the following ranks at each of
1,000,000,007; 1,000,000,009; and 998,244,353:

| Matrix | Rank |
|---|---:|
| Six candidates on selected ambient inputs | 6 |
| Six candidates on selected constrained inputs | 6 |
| Constrained candidates plus required target | 7 |
| Control: replace target by candidate zero | 6 |

The exported seven-by-seven augmented Gram minor has determinant

```
567935106 modulo 1000000007.
```

It is nonzero, so the characteristic-zero augmented coefficient matrix
has rank at least seven. The complete ambient sector has dimension six.
Therefore the required target is not the restriction of any operator
in that sector. Matching modular ranks are not being used as a
characteristic-zero upper bound: that bound comes from the complete
character calculation.

All mathematical arithmetic is on the GPU. Static operator/projector
bounds and a coefficient gate of 65,536 before Gram products keep exact
accumulations below int64 capacity. Host work is compilation, batching,
serialization, and provenance checks.

## 6. From the sector obstruction to the stated polynomial problem

Any extension into the full differentiated target could be composed with
the constant projector Pi_3003, yielding an extension in this sector.
The contradiction therefore rules out the full one-derivative map,
regardless of the unresolved second 462-sector channel.

Momentum homogeneity isolates degree three. Restriction is equivariant
between finite-dimensional homogeneous coefficient spaces; reductivity
provides an equivariant preimage whenever any polynomial preimage exists.
Thus neither noncovariant polynomial coefficients nor additional theta
blocks evade the tested component obstruction. Rational maps, a changed
comparison, other parents, and higher derivative targets are outside it.

## Receipts

- `results/scalar_theta26_character_inventory_v1`
- `results/scalar_theta26_fourform_operator_export_v1`
- `results/scalar_theta26_dressed_obstruction_v1`

The character inventory and obstruction are mathematical suites. The
operator export is a replayed dependency, not an extra theorem. Full
obstruction memcheck, racecheck, and two ordinary exact replays pass with
matching reports and payload bytes. The two ordinary runs together took
0.845 seconds, including host orchestration and IO.
