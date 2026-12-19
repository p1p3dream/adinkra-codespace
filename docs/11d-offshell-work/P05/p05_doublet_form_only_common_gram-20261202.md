# P05: common leading odd pairing on the metric-only relaxation

This follow-up tests only the [278-dimensional metric-input relaxation](p05_doublet_form_only_gram_relaxation-20261202.md). All form-input mixed equations are dropped. The 12 unchanged metric inputs retain all 36 mixed tuple relations. No candidate form response or auxiliary roster is introduced.

## Common matrix problem

After the old ordinary gauge quotient, write \(F_i,B_i\) for the fixed old arrows and \(K\) for the paired old fermion Hessian at \(e_0\). The relative old metric/form/fermion scales are \(1/2,1,-2\), retaining the literal form scale. Solve the metric-only mixed equations independently of any proposed form row:
\[
 D_i F_j|_M+D_j F_i|_M=0.
\]
The exact tuple space has dimension 278. Let \(V_i=V_i^+\) be its \(278\times 80\) evaluation matrix at charge \(i\), and \(V_i^-=\overline{V_i}\) in the conjugate opposite-weight basis. The common Gram must satisfy
\[
 \overline{V_i}^{\mathsf T} G V_i=-K(4I-F_iB_i)
\]
for each of the eight diagonal squares. For \(i<j\), where the charge Gram is zero, the polarized requirement is
\[
 \overline{V_i}^{\mathsf T} G V_j+\overline{V_j}^{\mathsf T} G V_i
 = K(F_iB_j+F_jB_i).
\]
Only one \(278\times278\) matrix is allowed in these equations. No positivity or assumed roster enters.

## Exact result

All eight diagonals admit a common matrix. The separate diagonal witness has 3,708 nonzero entries and is checked by exact substitution in all \(8\cdot80^2=51{,}200\) scalar cells. A modular solver was used to construct the candidate, not as the final test of equality.

There is also **one common matrix** satisfying all eight diagonal and 28 polarized equations simultaneously. The full witness over \(\mathbf Q(i)\) has 10,934 nonzero entries. Direct substitution checks all \(36\cdot 80^2=230{,}400\) scalar cells with zero residual. All targets are Hermitian in the conjugate pairing, so taking \((G+G^\dagger)/2\) gives a Hermitian witness; the saved-witness verifier checks that average as well. Thus no common-pairing contradiction survives in this relaxation, even after polarization.

The finite-field constraint ranks are 32,016 for the diagonals alone and 62,912 for the full system at both primes, with both split embeddings each time. SHA-256 of the diagonal witness is `2255e1597e5debbf44aaeeebe210a5fbca6f0bb88349f86645f123b8ef0438d6`; the full witness is `b17873923b2b943be41cd80e21b5a87205ada4004582ce7eb680699720a53dcc`.

The checker binds the complete metric-only tuple basis over \(\mathbf Q(i)\), streams sparse Gram equations modulo the two split primes in both embeddings of \(i\), and reconstructs exact coefficients. For a positive result it checks the resulting common matrix in characteristic zero; the modular ranks alone are not asserted to be exact dimensions of the full Gram solution space. Verification of a saved matrix can run without a Gram search.

## Scope

No form-input equations or actual field realization are imposed. No claim about a new gauge complex, full auxiliary brackets, polynomial Lorentz lifting, finite tilt, or an actual off-shell completion follows. This result answers only whether the tested leading old-fermion Gram contradiction survives the universal relaxation.

[Checker](../../../scripts/offshell11/p05_doublet_form_only_common_gram.py), [streaming solver](../../../scripts/offshell11/p05_doublet_form_only_gram_sparse.cpp), [diagonal witness](p05_doublet_form_only_common_gram_diagonal-20261202.json), and [full receipt](p05_doublet_form_only_common_gram_full-20261202.json).
