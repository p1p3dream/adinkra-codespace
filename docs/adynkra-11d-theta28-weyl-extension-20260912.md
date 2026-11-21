# The theta-28 Weyl block extends without derivative dressing

September 12, 2026.

## Result

The theta-28 Weyl-curvature block of the fixed constrained scalar map
has the ambient polynomial extension

```
F_(4,R) = -(3/2) Pi_W Alt_4[Q_R F_3] + 5 Pi_W W,
W_ab|cd = [i_p(C Gamma_3)_ab, i_p(C Gamma_3)_cd].
```

F_3 is the previously constructed theta-29 ambient fermionic curvature
operator. Pi_W is the certified algebraic Weyl projector. The bracket in
W is the six-term spinor-bilinear wedge defined in the dressed-four-form
proof. Alt_4 is the unnormalized four-term alternating sum over which
spinor input is used as the supersymmetry parameter.

Q_R is the bosonic curvature action

```
(Q_R(epsilon) C)_ab|cd
 = epsilon^T (p_c C Gamma_d-p_d C Gamma_c) C_ab
 + epsilon^T (p_a C Gamma_b-p_b C Gamma_a) C_cd.
```

Here the first C in each bilinear is charge conjugation; the two-form
spinor C_ab is the gravitino curl. The displayed formula is homogeneous
of degree two in p, is Lorentz-covariant, and has no chart denominator.
Its restriction to C agrees with the fixed physical scalar comparison.

The undifferentiated FOUR-FORM obstruction remains valid. This result
repairs only the Weyl sector, so there is no contradiction.

## 1. Correctly project before counting candidate directions

The exact character inventory gives three degree-two maps from Lambda^4 S
to the Weyl representation. One is p squared times its unique constant
Weyl map, and vanishes over the null-cone ring. Hence the coefficient
space relevant here is two dimensional.

The two earlier raw Riemann candidates became dependent after projection
onto algebraic Weyl curvature. Their unprojected residuals therefore did
not exclude the full Weyl operator space. The new squared contracted
three-form bilinear supplies an independent projected candidate.

The final two projected columns have a nonzero exact two-by-two minor on
the constrained source. They span the full two-dimensional null-cone
operator space. In particular, this is not a claim that the first two
unprojected guesses were a complete Weyl basis.

## 2. Frozen integer identity and normalization

The theta-29 payload exports the numerator 2520 F_3. Put

```
A = Alt_4[Q_R (2520 F_3)],
PA = 540 Pi_W A,
PB = 540 Pi_W W,
T12 = 12 F_(C,R) on the constrained source.
```

The final fixed identity is

```
-PA + 8400 PB = 75600 T12.
```

Dividing by 540 and then by 12 gives exactly the formula in the result.
The solve is diagnostic; acceptance uses these frozen coefficients on
the full constrained source, not just on its two pivot entries.

## 3. Coverage and controls

All 25,180 eligible spinor quadruples and all 3,025 ambient Riemann
coordinate rows are covered: 76,169,500 entries. Verified signed-gamma
support compression accounts for omitted structural zeros.

The full P540 payload from the earlier polynomial graviton certificate
is converted on the GPU into rows with at most 55 nonzero entries. Every
projector entry is checked to preserve the required support bucket. This
avoids a dense 3,025-wide product for every source column. The device also
checks `P540 T12=540 T12` on the entire target, binding the physical target
to the algebraic Weyl image rather than assuming that projection is harmless.

The frozen identity has zero residuals. Separate changes to its two
operator coefficients are detected. The nonzero pivot minor, reduced
rational coefficients, and exact replay data are exported in the payload.
All coefficients and accumulated products use GPU integer arithmetic.

Lorentz covariance and the complete fibre join give the equality over
the nonzero complex null orbit; torsion-freeness extends it to polynomial
constrained sections. This is the same global-identity argument as for
the earlier theta-29 and differentiated-four-form constructions.

## 4. Current practical endpoint

For the target p tensor F_C, ambient blocks are now available at theta
levels 30, 29, and 28:

- theta 30: multiply the constant four-form seed by p;
- theta 29: multiply the known fermionic curvature extension by p;
- theta 28: use the explicit differentiated-four-form formula and p times
  the present undifferentiated Weyl extension.

The next level is theta 27. Its fermionic curvature action requires both
R and p tensor G, precisely the two bosonic ingredients now available.
That supplies a concrete next candidate, but antisymmetrizing it is not
automatically a valid extension. Any required correction must be tested
on the whole source span.

There are fourteen potentially nonzero theta levels still below this
checkpoint, down to fourteen. This is a count of blocks, not a wall-time
estimate. The factored all-level degree-sixteen dressing construction
remains the finite upper bound; the present work is minimizing that cost.
No full off-shell target or raw-superfield decomposition is claimed.

## Receipts

Source: `cuda/scalar_theta28_weyl_extension.cu`.
Directory: `results/scalar_theta28_weyl_extension_v1`.
Full custom-kernel memcheck, full racecheck, two ordinary exact replays,
and source/artifact/binary provenance checks pass. Payload header
`TH28WEY1` records the projector/identity statistics and exact pivot data.
