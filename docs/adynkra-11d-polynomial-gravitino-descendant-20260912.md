# Polynomial gravitino descendant and explicit gauge witness

## Status and scope

The queue completed successfully at 08:56:13 UTC on September 12. Full
memcheck, full executable racecheck, and two ordinary exact replays passed.
Two ordinary replays took 0.399 seconds total. The new result is a polynomial
first-descendant identity, not merely a null-fibre image rank.

The 1,408-dimensional space below is a Lorentz-covariant **parameter space**,
not 1,408 physical fermions. The physical gravitino still has 128 states.

## 1. Complete gamma-traceless two-form-spinor projector

For an antisymmetric tensor-spinor Z_ab, define

```
t_b = Gamma^a Z_ab,
t = Gamma^b t_b,
Pi Z_ab = Z_ab - (Gamma_a t_b - Gamma_b t_a)/9 + Gamma_ab t/90.
```

The device exports 90 Pi and verifies

```
(90 Pi)^2 = 90 (90 Pi),
Gamma^a (Pi Z)_ab = 0,
trace(90 Pi) = 126720.
```

Thus Pi has exact characteristic-zero rank 1,408. Its image is the entire
gamma-traceless kernel: the formula is the identity whenever t_b=0. This
does not rely on modular rank bounds or an unverified representation label.
The complementary 352 dimensions are the image of gamma exterior
multiplication on vector-spinors.

## 2. Constant map from the four-form seed parameters

Let H_abcd be an ordinary four-form parameter, now tensored with a spinor
supersymmetry parameter. Suppressing that spinor index, write

```
W = sum_(a<b<c<d) H_abcd Gamma^abcd,
V_m = sum_(a<b<c) H_mabc Gamma^abc,
K_am = sum_(c<d) H_amcd Gamma^cd,
Phi_am = 15 K_am + 5 (Gamma_a V_m - Gamma_m V_a) - 2 Gamma_am W.
```

The identities Gamma^a K_am=-3 V_m and Gamma^m Gamma^a K_am=-12 W show
`Phi=15 Pi K`. The device independently verifies Gamma^a Phi_am=0.

For a two-form-spinor Z, let E(Z)=Gamma_(2) wedge Z, using six unnormalized
exterior-product terms. The complete matrix identity is

```
Phi E = -315 Pi.
```

It is checked on every two-form-spinor input, not just selected physical
states. Therefore `-E/315` is a right inverse of Phi on the gamma-traceless
space. Phi maps the full 10,560-dimensional four-form-spinor parameter space
onto all 1,408 gamma-traceless parameters. Its kernel has dimension 9,152,
with an explicit projector `I-(-E/315)Phi` onto that kernel.

For the normalization Y=Phi/15, the corresponding right inverse is -E/21.
These are constant rational maps, with no momentum denominators.

## 3. The polynomial physical representative

Put U=slash(p), s=p^2, and v=p^a V_a. Define

```
psi^Phi_m = U p^a Phi_am,
chi = -10 v - 4 U W,
X_m = 4 Gamma_m W - 10 V_m.
```

Start from the polynomial three-form seed potential
`A_seed=2 i_(p sharp) H`, so `G_seed=2 p wedge i_(p sharp) H`.
Let delta psi_seed be its supersymmetry variation using the pinned field
normalization. The exact identity is

```
5 (6 delta psi_seed_m) - 2 psi^Phi_m = p_m chi + s X_m.
```

All 7,666,560 quadratic momentum coefficients pass. They cover all eleven
output vector components, all 330 four-form inputs, all 32 parameter-spinor
inputs, and all 66 quadratic monomials. Every contributing Clifford word
has one common signed-permutation output per such input; the code checks
that support alignment as well as its coefficient. It does not silently
ignore the other spinor rows.

Changing the coefficient of U W in chi from minus four to minus three
produces 1,277,760 nonzero residuals.

Modulo s, the normalized result is

```
delta psi_seed_m = U p^a Y_am + p_m chi/30,
Y = Phi/15.
```

The second term is an explicit ordinary gravitino gauge transformation.
The first term is a polynomial representative. Antisymmetry and gamma
tracelessness of Y imply

```
p^m psi_m = 0,
Gamma^m psi_m = 0,
U psi_m = 0 modulo s.
```

Hence the representative obeys the massless Rarita-Schwinger equation.
This is an algebraic equation-preservation proof for the seed descendant,
not an inference from a favorable null evaluation.

## 4. Parameter gauge generators: analytic next step

The following is an analytic derivation for the ordinary Y parameter module,
not yet a separate device receipt or a full scalar-source gauge resolution.
Let d=p wedge, delta=i_(p sharp), and let gamma exterior multiplication be t.
Write g for gamma contraction. The physical curvature operator on an
unprojected two-form-spinor Z is

```
C(Z) = d U delta Pi Z.
```

Using the Clifford and exterior identities gives

```
C(Z) = d U delta Z - (s/9) d gZ
        - (1/9) d t U delta gZ + (s/90) d t g^2 Z.
```

Consequently the following polynomial gauge operators map to zero modulo s:

```
K = Pi (d Lambda_(1) + U Sigma_(2) + delta Omega_(3)).
```

For example, delta g d Lambda=U delta Lambda-s gLambda, so its contribution
to C has an overall factor s. For U Sigma, use
delta g U Sigma=-U delta gSigma. For delta Omega, delta^2=0 and
delta g delta=0. The remaining displayed terms already carry s.

At a nonzero null fibre, quotienting unprojected two-form-spinors by
images of d, U, and delta leaves a transverse vector with sixteen spinor
coordinates, dimension 144. Quotienting gamma exterior multiplication
removes the sixteen-dimensional transverse gamma trace, leaving 128.
Equivalently, within im Pi the proposed gauge image has dimension 1,280.
This gives a route to pointwise completeness of these generators. It must
not be promoted without qualification to exactness at p=0 or a complete
affine gauge-for-gauge resolution.

## Artifacts

- `cuda/scalar_gravitino_polynomial_lift.cu`
- `scripts/run_scalar_gravitino_polynomial_lift.py`
- `scripts/run_scalar_gravitino_polynomial_lift.sh`
- `results/scalar_gravitino_polynomial_lift_v1/report.json`

Payload `GRAVPOL1` contains signed-permutation columns of 90 Pi indexed by
`[55 output pairs,55 input pairs,32 input spinors]`, then Phi indexed by
`[55 output pairs,330 input four-forms,32 input spinors]`. Each column stores
two little-endian int32 values: output spinor and coefficient.
