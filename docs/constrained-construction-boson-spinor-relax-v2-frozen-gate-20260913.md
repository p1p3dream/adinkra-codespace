# Frozen ordinary-spinor lower-law relaxation

September 13, 2026. Test the smallest new lower-height fermion type.

Allow arbitrary additional ordinary spinors chi of engineering dimension
1/2 to enter the lower bosonic laws, while retaining the original old
psi columns b and the old boson-to-psi map f. The only Lorentz maps from
S_charge tensor S_chi to the original full bosons are

```
dh_alpha(chi)_ab = eta_ab bar(e_alpha) chi,
dA_alpha(chi)_abc = bar(e_alpha) Gamma_abc chi.
```

The STF metric 65 is absent from S tensor S. The scalar and three-form
occur once. For any form X of degree p=0,...,5 the new spinor variation
has a unique constant charge map

```
e_beta(X) = sum_I Gamma^I e_beta X_I.
```

No hook occurs in S tensor S, so these spinors cannot cancel the previous
hook compatibility witnesses. Their exclusion remains unchanged.

## Explicit relaxed equation

For each form allow independent coefficients in

```
a S(b,L1) + b S(b,L2) + u S(dh,e) + v S(dA,e) = 0.
```

At p=0 omit the L2 column. This is a linear overapproximation of shared
couplings across any number of spinor copies: no cross-irrep product or
shared-normalization constraint is imposed. A negative restriction on l
therefore remains necessary for the actual architecture.

The expected always-allowed relation is

```
S(b_h,L1) = 2 S(dh,e),
S(b_A,L1) = -3 S(dA,e).
```

The open question is whether any L2 coefficient survives the relaxed
full-potential equation. Use all 231 bosons, no timelike quotient and no
Euler equations. All lower gamma-index conventions match the preceding
form/hook compatibility gates.

## Exact certificate

Select independent coefficient rows from a deterministic 4096-entry
sample using exact integer minors of size at most four. Export the
selected rows, pivot columns and nonzero determinant. Cramer's rule gives
an integer kernel basis with an independent nonzero free-coordinate
minor. Check every entry of every candidate relation on the GPU. Thus
the sample only finds a prospective certificate; exhaustive verification
provides its rank upper bound, and an exact minor provides its lower bound.

All entry magnitudes are checked at most 16. Determinants have order at
most four, so each has absolute bound 24*16^4. Signed int64 arithmetic is
therefore ample. Independently evaluate 4096 dense products per column,
using 352 terms for old b*l and 32 for the added spinor routes. Preserve
normal/memcheck/synccheck/replay and all input/artifact bindings.

If only L1 survives, all constant old-gravitino auxiliary images lie in
Gamma_a S, of dimension at most 32 at fixed charge. Under the retained
old b/f columns this still cannot factor the original rank-145 defect.
Any resulting exclusion must retain these premises and must not cover
lower tensor-spinors, derivative-dependent injections, altered original
b/f columns, new gauge structures, or completed scalar-U constructions.

## v2 certificate-selection correction

The first run failed closed at p=4 because the deterministic sample missed
an independent row. Its proposed relation failed 42240 full entries; the
failed logs and input bindings remain in the v1 family. No result was
promoted from that run.

v2 uses the same equation and full verification, but seeds each fit with
the two exact nonzero-minor rows exported by the separately sealed form
compatibility gate. Its binary receipt and seal are explicit inputs.
These rows ensure all previously certified L1/L2 directions are present.
Additional columns are still selected from the deterministic sample, so
exhaustive verification remains the essential rank-upper certificate.
