# Next target: polynomial graviton descendant

Status: this proposal was implemented and validated. The authoritative
proof and scope are in `adynkra-11d-polynomial-graviton-descendant-20260912.md`.
The original derivation below is retained as work history.

Let Y_ab be the gamma-traceless two-form-spinor parameter and
psi_a=slash(p) p^c Y_ca. Apply a second supersymmetry parameter epsilon.
Write B_ab=epsilon^T C Gamma_ab and define the pair-symmetric tensor

```
T_ab|cd = B_ab Y_cd + B_cd Y_ab.
```

Spinor contraction is implicit. The candidate Weyl tensor is

```
Omega_ab|cd = 2 T_ab|cd + T_ac|bd - T_ad|bc = 3 Weyl(T)_ab|cd.
```

Pair symmetries are explicit. The combination removes the four-form
antisymmetrization. Gamma tracelessness of Y makes the Ricci trace of T
zero, so no further Ricci subtraction should be needed.

The proposed exact field identity is

```
delta h_ab = -(1/3) p^c p^d Omega_ac|bd + p_a xi_b + p_b xi_a,
xi_a = epsilon^T C p^c Y_ca.
```

The four-form subtraction drops out of the double momentum contraction.
Thus this should give a polynomial transverse-traceless graviton
representative, with an explicit diffeomorphism parameter, at all momenta.
On p^2=0 the representative satisfies the linearized Einstein equation.

## Candidate completeness witness

For a Weyl tensor W_ab|cd, set

```
Y_ab,alpha^beta = sum_(i<j) W_ab|ij (Gamma^ij C^-1)^beta_alpha.
```

The Weyl algebraic Bianchi and Ricci identities imply gamma-tracelessness
of each Y_ab,alpha. Contracting over alpha in the second transformation
uses trace(Gamma_ab Gamma^ij)=-32 delta_(ab)^(ij), with ordered pairs.
This predicts

```
Omega(Y(W)) = -192 W.
```

Thus -1/192 times this map would be a constant right inverse onto all 1,144
Weyl parameters. This needs a convention-bound exact verification. It is
not yet a claimed result.

## Bounded GPU plan

1. Verify the polynomial field/gauge identity coefficient by coefficient.
2. Verify the pair symmetries, algebraic Bianchi identity, and Ricci trace,
   using the sealed 90 Pi gamma-traceless projector on input Y.
3. Construct the ordinary Weyl projector on the 3,025 ordered-pair ambient
   coordinates and verify its trace 1,144 and idempotence.
4. Verify the trace-based right inverse with all conventions bound.

The Weyl projector denominator can be cleared by 540 (pair symmetrization,
four-form removal, and denominators nine and ninety). If dense projector
composition is useful, split bounded integer coefficients into low/high
base-sixteen int8 pieces and use exact int32 tensor-core GEMMs. Three
products suffice via (low+high)^2-low^2-high^2; reconstruct in int64.
Do not use unbounded FP32 accumulation or modify earlier certified sources.

Completeness here concerns the ordinary Weyl parameter space. Even a
successful result will not by itself resolve the full scalar-source gauge
module or off-shell superfield decomposition.
