# P05: the Dirac-dressed row fails the common Ward-linked odd square

The [quadratic row](p05_doublet_dirac_quadratic_ward-20261202.md) has a regular polynomial \(B\leftarrow Y\) reciprocal, and its mixed row system passes the individual projected rank screen. The fixed rank-36 old-fermion defects also factor individually through the projected row spaces. They cannot, however, be realized by one auxiliary bosonic pairing for all eight charges. Charges 0 and 1 already prescribe different bilinear values on the same pair of vectors.

## Paired-sign setup

Use the actual old pure-time gauge quotient \(44|80\), without Euler reduction. Write \(F_i\) for the coefficient of \(t\) of the fixed old forward arrow on \(p=t e_0\) and \(B_i\) for the fixed old return. The literal test gives \(B_iF_i=4I_{44}\) for every charge. Define the fixed positive-weight old odd-square defect
\[
 R_i=4I_{80}-F_i B_i.
\]
The signed opposite-weight defect is its conjugate in the conjugate old field basis. The odd Hessian coefficient \(K=K_{F,-+}(e_0)\) uses the archived fermionic Euler symbol paired with the opposite signed inclusion and restricted to the actual quotient. Keep the literal form Hessian scale used in the earlier reciprocal; the compatible pure-time scales relative to the paired archived rows are \(1/2\) for the metric, \(1\) for the form, and \(-2\) for the fermion. This verifies the old mixed Ward identity for all eight charges on the ray. The resulting \(K\) has rank 80 and \(K^\mathsf{T}=\bar K\), with the odd parity supplied by the degree-one dependence on \(p\).

Use complete bases of the two mixed tuple kernels. In this frame \(F_i^-=\overline{F_i^+}\) and \(E_i^-=-\overline{E_i^+}\), with the latter sign from the pinned Dirac pairing. The opposite tuple basis is obtained by conjugation and reversing the \(P\) slot; exact substitution verifies the opposite mixed equations. Both bases have dimension 96. Denote by \(V_i^\pm\) their \(96\times80\) evaluations on the \(D_i\) slots. The \(D\) evaluations themselves obey \(V_i^-=\overline{V_i^+}\).

The individually necessary factorizations hold. On each sign and for each charge, stacking the rows of \(R_i\) with its \(D_i\) evaluation keeps rank 62, while \(R_i\) has rank 36. For the paired target \(-K R_i\), its columns satisfy the corresponding opposite-side factorization as well. A failure cannot be inferred just from an individual rank or kernel test.

## One common bilinear and an exact diagonal inconsistency

Write \(D_i^\pm=S_\pm V_i^\pm\), where each row of \(S_\pm\) selects one entire mixed tuple for an auxiliary boson. Let \(H=K_{X,-+}(0)\) be the common degree-zero auxiliary boson Hessian between the signs, and \(C_i^+\) the zero-order arrow from auxiliary bosons to old fermions. The opposite Ward block gives
\[
 K C_i^+=-(D_i^-)^{\mathsf T}H .
\]
The leading old odd square requires \(C_i^+D_i^+=R_i\). Therefore all eight diagonal equations must hold with **the same** matrix \(G=S_-^{\mathsf T}H S_+\):
\[
 (V_i^-)^{\mathsf T}G V_i^+=-K R_i .
\]
The test allows an arbitrary complex \(96\times96\) matrix \(G\). It does not impose positivity, a real-form constraint, or a bound on the number of even auxiliary fields. Inconsistency in this relaxed problem excludes any actual such paired Hessian.

For charges 0 and 1 the positive evaluation images intersect in dimension 42, and the opposite images are their conjugates. On this intersection the two prescribed paired forms differ by a matrix of exact rank 8. In particular the receipt lists old preimages \(w_l^{(i)},w_r^{(i)}\) for \(i=0,1\) with identical left evaluations and identical right evaluations:
\[
 V_0^- w_l^{(0)}=V_1^-w_l^{(1)},\qquad
 V_0^+ w_r^{(0)}=V_1^+w_r^{(1)}.
\]
In the pinned zero-based 80-coordinate quotient, the charge 1 right preimage is \(i e_{10}+e_{25}\) and its opposite left preimage is the conjugate. The two right-hand-side contractions \((w_l^{(i)})^{\mathsf T}(-K R_i)w_r^{(i)}\) are \(90416/49\) and \(48\), a difference of \(88064/49\). One common \(G\) cannot take both values. This is an exact two-diagonal inconsistency certificate, not eight independent fits or a positivity argument.

## Scope and remaining blocks

This rejects the fixed quadratic attachment with the archived old arrows, the unchanged actual untilted ray gauge quotient, and the regular separated algebraic Ward pairing. It does not overturn its earlier polynomial reciprocal or mixed linear rank passes. It does not exclude a different quadratic row, a different old gauge/arrow presentation, or a nonregular auxiliary mechanism.

Polarized old odd brackets were not needed. The other mixed charge equations beyond the previously solved leading row constraint, auxiliary even and odd translation brackets, other Ward blocks, and polynomial continuation away from the ray remain untested for this attachment. No candidate is advanced to those tests after this diagonal failure.

[Checker](../../../scripts/offshell11/p05_doublet_dirac_quadratic_odd_square.py) and [exact receipt](p05_doublet_dirac_quadratic_odd_square-20261202.json). Receipt SHA-256: 2ce2137dbe651f6ec7b70a346842bc499e32641513b83c80fab4111dec242309 (byte-identical local replay).
