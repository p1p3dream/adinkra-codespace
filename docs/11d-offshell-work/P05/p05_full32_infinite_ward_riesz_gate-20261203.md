# A finite Riesz cluster restores the strict Clifford determinant gate

An infinite Hilbert-space Ward kinetic does not evade the finite determinant test **if** a perfect bounded Ward reference exists on the same completed domains and the reference-identified kinetic has an isolated finite zero cluster. Under these hypotheses the singularity is a finite strict full-32 Clifford endomorphism. Its determinant order in the unramified \(\delta\) has to be a multiple of \(65{,}536\), incompatible with the ordinary order 256 if all elementary zeros are to be the ordinary simple ones. Fredholmness alone does not give the required spectral isolation. Moreover, the archived weighted-head Hilbert shift has no perfect continuous Ward reference on its stated domains at the null point.

## Assumptions and finite reduction

Use fixed complex Hilbert spaces \(X_\pm\) on the two opposite traits, representing the Hausdorff actual gauge quotients, and the continuous complex-linear opposite dual \(X_-'\). In local trivializations assume:

* \(K(\delta), B(\delta): X_+\to X_-'\) are bounded, norm-holomorphic and even. The reference \(B\) is an isomorphism with bounded inverse at \(\delta=0\), hence also nearby.
* The \(Q_{\pm,a}(\delta)\) are bounded holomorphic operators with all 32 Clifford brackets strict on the entire quotient, before imposing \(K\). Their translation form is nondegenerate for \(\delta\ne0\). Both \(K\) and \(B\) obey the same Ward identities, including the parity sign in the induced opposite dual charge \(D_a\): \(KQ_{+,a}=D_a K\), \(BQ_{+,a}=D_a B\).
* Zero is excluded from the spectrum of \(A(0)\) or is an isolated spectral point of **finite algebraic multiplicity**, where \(A=B^{-1}K\). In the latter case take a contour separating exactly this finite cluster from the remaining spectrum. Assume generic invertibility of the cluster if a finite determinant order is to be assigned.

Then \(A Q_{+,a}=Q_{+,a} A\), and parity commutes as well. The Riesz projection
\[
 P(\delta)=\frac1{2\pi i}\oint_\Gamma(\lambda I-A(\delta))^{-1}\,d\lambda
\]
is finite rank and norm-holomorphic for small \(\delta\). A fixed uniform resolvent bound on the contour at zero and a Neumann argument justify retaining the contour. It commutes with the charges and parity because every contour resolvent does. This is the usual analytic spectral projection construction, as in [Kato, *Perturbation Theory for Linear Operators*](https://link.springer.com/book/10.1007/978-3-642-66282-9). The operator \(P(\delta)P(0)+(1-P(\delta))(1-P(0))\) trivializes the cluster and its complement holomorphically near zero, since it is the identity at zero. The complement is holomorphically invertible. Neither a determinant of an infinite operator nor compactness of the tail is assumed.

In the fixed finite cluster frame the induced charges really close strictly. At every nonzero \(\delta\) they give a module for \(\operatorname{Mat}_{65536}(\mathbb C)\), and the finite \(A\)-block commutes with them, so its characteristic polynomial there is the \(65{,}536\)-th power of a monic polynomial. This proves the divisibility over the **unramified** analytic ring without choosing a square root of \(\delta\): recursively recover the coefficients of the monic root from the highest terms of the holomorphic characteristic polynomial, dividing by \(65{,}536\). These coefficients are holomorphic and the polynomial equality extends across zero. In particular the nonzero finite determinant has order a multiple of \(65{,}536\). In the case of an empty cluster the order is zero. Analytic invertible changes by \(B\), the cluster frame, and the complementary operator cannot change the finite singular length or its elementary orders.

This is conditional on an actual finite isolated spectral subspace in the reference-identified variable. It does not turn an observed compressed pole into a claim about all elementary factors. If the full singularity is required to consist of just the ordinary 256 simple elementary zeros, the conditional gate rules that out. Unbounded charges would need a separate proof that contour resolvents preserve their domains and commute there; formal commutation on a dense test core is not enough.

## Fredholm and a finite pole need not isolate the spectral point

Let \(S\) be the unilateral shift and \(P_0\) the projection to the zeroth vector, and take
\[
 A(z)(x,y)=(Sx+zP_0y,S^\ast y)
\]
on two copies of \(\ell^2\). At zero \(A(0)=S\oplus S^\ast\) is Fredholm of index zero. Zero is **not** spectrally isolated: \(S^\ast\) has eigenvalues throughout the open unit disk. Nevertheless
\[
 A(z)^{-1}(u,v)=(S^\ast u,Sv+z^{-1}P_0u)
\]
for \(z\ne0\), an exact two-sided norm-meromorphic inverse with a rank-one simple residue. The identities \(S^\ast S=I\), \(SS^\ast=I-P_0\) prove the formula without finite-section artifacts. This distinguishes a pole in the external normal parameter from spectral isolation of eigenvalue zero of the reference-identified central operator. Even tensoring the example with a finite strict Ward module leaves this distinction intact; the counterexample is about a specified reference, not the nonexistence of every possible reference.

## The failed reference hypothesis for the archived Hilbert shift

On the archived domains the total field at either sign is a weighted finite head \(L_\pm\) and two square-summable regular exterior tails. The regular block pairing on \(V_\pm\) is perfect, but it is not a perfect Ward reference on these same total domains. There is an invariant obstruction to any such reference at zero.

For the sixteen null radical charges on each domain put
\[
 {\cal S}=\bigcap_i\ker Q_i,\quad
 {\cal N}=\sum_i\operatorname{im}Q_i,\quad
 \Omega=Q_1\cdots Q_{16}.
\]
Here \(\operatorname{im}\Omega\subset{\cal S}\) and \({\cal N}\subset\ker\Omega\). The image subspaces in this model are closed: on each regular block they are fixed coordinate subspaces, uniformly on the repeated Hilbert summands; the head is finite. A perfect opposite Ward reference would pair
\[
 {\cal S}_+/\operatorname{im}\Omega_+
 \quad\text{perfectly with}\quad
 \ker\Omega_-/{\cal N}_- .
\]
Indeed the annihilator of \({\cal N}_-\) is \({\cal S}_+\) by the individual Ward identities, and the annihilator of \(\ker\Omega_-\) is \(\operatorname{im}\Omega_+\) by their reversed product, up to the harmless parity signs. Surjectivity on the quotient dual follows from extension of continuous linear functionals and the bounded perfect reference.

The regular contraction blocks contribute zero on either side of this reduced comparison: the full product maps top to vacuum, so \(\operatorname{im}\Omega={\cal S}\) and \(\ker\Omega={\cal N}\). On the weighted head the contraction out of top degree vanishes at zero; the wedge from degree 15 **into** top survives. The socle is vacuum plus top, the sum of images is degrees 0 through 14 plus top, and the full product is zero. Thus the head contributes **two** active simples on the first side of the displayed comparison and **sixteen** on the opposite side. They cannot be dual. The checker verifies the analogous finite word operations for four radical charges; the sixteen-charge count follows from the stated exterior degrees. In particular the shift's two ordinary-direction simples do not contradict the Riesz gate: it lacks the same-domain perfect reference, not just an established spectral contour.

The bare unilateral shift also has nonshell cokernel, and the dense difference-gauge trial lacks the required Hausdorff actual quotient. The rapid-tail Fréchet construction is not a fixed Hilbert isomorphism with its opposite continuous dual; its missing boundary functional is part of the stated failure. A genuinely different coupled tail with an observable-only source contract, moving/unbounded common domains, or no same-domain perfect Ward reference remains outside this gate and must establish its old residue and absence of extra Euler modes separately.

Replay:

    out=$(mktemp)
    python3 scripts/offshell11/p05_full32_infinite_ward_riesz_gate.py > "$out"
    cmp "$out" docs/11d-offshell-work/P05/p05_full32_infinite_ward_riesz_gate-20261203.json

Receipt SHA-256: b84df0ff9fcc774a52327b409ab30bed62300828a82747d73e21c29b6e2e3333.
