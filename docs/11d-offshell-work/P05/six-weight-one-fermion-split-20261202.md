# Decouple the propagating gravitino on signed weight +1

The [transported charge witness](p05_doublet_gauge_spin32-20261202.md) passes its byte-identical replay. It is produced from the original metric seed by Q0, Q4, Q5 in that order, with a nonzero gamma-traceless curvature for every real nonzero tilt on the specified curve. Here we isolate the ordinary kinetic that carries that curvature. This is a target for construction, not an auxiliary action.

Let M range over the six momentum axes (0,1,2,3,4,7) and i over the remaining Euclidean five (5,6,8,9,10). Make the following constant change of variables on the ordinary vector-spinor:
```
s     = sum_i Gamma^i psi_i
psi_i = chi_i + Gamma_i s/5,          sum_i Gamma^i chi_i = 0
psi_M = r_M - Gamma_M s/4.
```
The time gamma on the last line has a **lower** index. On this plane delta psi_i=0, so the eight spinor gauge parameters act only on r_M by delta r_M=p_M epsilon. The coefficient -1/4 cancels the cross coupling of the internal trace with r: in six external dimensions the external contraction of Gamma^(MNP) with Gamma_P gives (6−2) Gamma^(MN). The 1/5 coefficient is the inverse Euclidean internal trace.

In coordinates (r,chi,s) of dimensions (48,32,8), the six literal Rarita coefficients split into the external Rarita-Schwinger block, an ordinary Dirac block on the internal gamma-traceless subspace, and **9/20 times** the ordinary Dirac block for s. The normalization here is the raw opposite-weight variational convention, not a fermionic positivity statement. The checker verifies every cross block, both directions, for each of the six independent momenta. It reconstructs all 352 ordinary ambient equation rows from this restriction. This is a polynomial equality before imposing a shell, not a fit to the charge witness.

At pure time the three ranks are (40,32,8). At the two tilted null test points they are (28,16,4), leaving **12,16,4 physical fermionic modes** respectively after removing the eight spinor gauge directions in r. The same smooth-null counts follow from the displayed six-dimensional kinetic forms by Lorentz covariance. No external spin-2 wave is required. The trace shift adds only an external gamma trace to the screened slots 2,3,4. Their spin-3/2 projection therefore sees r_M alone, not either Dirac sector, on the witness curve. The split is a field redefinition of the ordinary kinetic, not an assertion that the supersymmetries preserve these three summands separately.

[Checker](../../../scripts/offshell11/p05_six_weight_one_fermion_split.py), [receipt](six-weight-one-fermion-split-20261202.json), and [bosonic counterpart](six-weight-one-bosons-20261202.md).

**Review scope:** The 9/20 uses the ordinary opposite-weight pairing and does not establish positivity. Of the twelve Rarita-sector wave dimensions at this weight, the screened spin-3/2 projection has rank eight, not twelve. Independent read-only inspection confirmed both distinctions and the trace shifts against the archived checker.
