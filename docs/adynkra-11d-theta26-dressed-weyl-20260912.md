# One-derivative theta-26 Weyl comparison

## Status and boundary

The full exact identity, input export, memory check, full race check, and
two ordinary byte-identical replays pass. The ordinary pair took
2.604 seconds combined, including host IO. This is suite 38.

This is a polynomial ambient extension of one derivative of the on-shell
constrained comparison. It is not a new off-shell closure or irreducibility
claim. Multiplying by one further momentum supplies the Weyl block for
the two-derivative construction whose four-form block is sealed in suite 37.
Lower levels theta 25 through 14 remain unfinished.

## Frozen operators

Let A0 and A1 be the first two primitive theta-27 fermionic ambient
operators defined by suite 33. They have homogeneous momentum degree two.
Let Q_R be the fixed curvature supersymmetry arrow to Weyl curvature,
with the conventions of the component and curvature-chain certificates.

On all of Lambda^6 S, define degree-three operators

```
W0 = (540 Pi_W Alt_6[Q_R A0]) / 360,
W1 = (540 Pi_W Alt_6[Q_R A1]) / 360.
```

The export evaluates these definitions on the entire ambient source,
not just its constrained subspace. It independently descends the physical
target from the four active omissions of the theta-27 target T216:

```
T864 = 864 F_C,R.
```

The target passes `P540 T864 = 540 T864`. All divisors are exact global
integer divisors at the fixed momentum and hence fixed rational operator
normalizations, not momentum-dependent denominators.

On Lambda^6 S use the same source operation as suites 34 through 37:

```
E_e = D(Gamma_lower_e) D(slash p).
```

The rightmost source operation acts first. The target is V tensor Weyl.
Let L be twice the mixed vector/Weyl Lorentz Casimir, implemented by the
covariant tensor action on the four Weyl indices. Its three eigenvalues
are -4, 4, and 20. The Cartan-sector projector is

```
P192 = L^2 - 24 L + 80 = 192 Pi_7150.
```

The exploratory sample verifies the cubic identity
`L^3 - 20 L^2 - 16 L + 320 = 0` and reconstructs the following fixed
rational formula. The global certificate tests the formula directly,
without requiring completeness of the sampled operator span.

## Full-source identity

Set

```
R_e = p_e (45632 W0 - 22880 W1) - 4536 W0 E_e.
```

The verified identity is

```
P192 R_e = 1485 * 192 * p_e T864.
```

Thus

```
F_d,e = Pi_7150 R_e / (1485 * 864)
```

is a polynomial degree-four ambient extension of `p_e F_C,R`. There is
no inverse momentum or chart denominator. The numerical equality is
checked against the unprojected physical target, not merely its Cartan
projection, so no discarded target component is hidden by the test.

The frozen sample coefficients are reconstructed on the GPU and converted
to the primitive integer tuple `(45632,-22880,-4536;1485)` there. The full
run does not refit any coefficients or select favorable source samples.

## Coverage and arithmetic

- All 828,296 constrained source sextuples.
- 33,275 raw vector/Weyl tensor rows.
- 856,280,096 stored support coefficients, with all remaining entries
  accounted for by signed Clifford XOR support.
- Zero exact residuals in every certified replay.
- 6,078,464 nonzero target-coefficient mutation entries.
- Maximum recorded pre-projection intermediate magnitude 246,343,680.
- Sparse mixed-Casimir rows have at most 18 entries.

The target catalog has at most 1,471 rows per support key. The final
implementation allocates 2,048 rather than 4,096 rows per key, halving
its three large work buffers without reducing coverage. Source E steps
are computed once per source key and reused across target rows. The
fixed numerator is assembled before projection, avoiding a giant
three-candidate matrix.

Arithmetic, source actions, target actions, and residual checks run on
the GPU with exact signed integers and overflow gates. Host work is
compilation, orchestration, artifact IO, and hashing. Sanitizer utilization
is not a measurement of peak arithmetic throughput.

The source constraint and operator definitions are Lorentz covariant.
Checking the complete constrained fiber at the pinned nonzero null
momentum therefore propagates by covariance over the nonzero null orbit,
with the same homogeneity and punctured-cone scope as the preceding
comparison certificates. No assertion about a new unconstrained
supersymmetry action on the ambient source is added.
