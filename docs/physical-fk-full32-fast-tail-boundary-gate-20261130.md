# Fast auxiliary tail: one unpaired kernel, but no old wave pairing

30 November 2026.

A rapidly decreasing, coupled 32-charge tail can leave **one** active simple in the null Euler kernel on the two local normal charts. It does not realize the old wave. The missing opposite field is a boundary sequence in the continuous dual, not a rapidly decreasing field. The crossing on the admissible fields is zero, and a source dual to the apparent wave cannot be solved even off shell. Admitting precisely the missing boundary sequences restores the pairing and restores **two** active simples. This rejects a specified infinite completion, not infinite towers in general.

## Field spaces, charges, and action

Work on the two normal charts \(p_\pm(s)=\pm((1+s)e_0+e_1)\), with \(s\) close to zero. Use the [strict normal modules](physical-fk-full32-hilbert-shift-tower-gate-20261129.md): the active simple has dimension \(128\mid128\); the regular Clifford module \(V_\pm\) adds the sixteen normal exterior directions with charges \(\iota\pm s\varepsilon\); the regular lattice \(L_\pm\) weights only normal exterior top degree by \(s\). The intertwiner \(J_\pm:L_\pm\to V_\pm\) is the identity except for that factor \(s\). Use the perfect even cross pairing \(B\) on the regular modules at opposite momenta, with the formal parity signs as in the finite head construction.

At stage \(N\), take \(L_\pm\oplus V_\pm^N\) and \(V_\pm^N\), with zero-append inclusions into stage \(N+1\). Complete the finite-support tails in the Fréchet space
\[
 E(V)=\bigcap_{c=1,2,\ldots}\ell^2(e^{2cn};V),\qquad
 \|w\|_c^2=\sum_{n\ge0}e^{2cn}\|w_n\|^2.
\]
Finite-support sequences are dense by truncation in each seminorm. The fields are \(X_\pm=L_\pm\oplus E(V_\pm)\) and \(Y_\pm=E(V_\pm)\). The action takes values in the **continuous complex-linear dual** at opposite momentum. For a tail this is \(\bigcup_c\ell^2(e^{-2cn};V^\vee)\) as a set, paired by the component sum: a continuous functional is bounded in one seminorm, extends to its weighted Hilbert completion, and is represented by its Hilbert dual. In particular \(E(V)\) is strictly smaller than the dual after identifying coefficient spaces by \(B\). The test sources below are the charge-stable finite head covectors and rapidly decreasing tail covectors in this dual. No claim is made that they are a physically selected auxiliary source contract.

Let \(S\) be the right shift, \(E_0\) the insertion at slot zero, and \(z=1+s\), the same at both signs. Put
\[
 T_z=I-zS,\qquad F_\pm(x,w)=E_0J_\pm x+T_z w.
\]
These are continuous nearest-neighbor maps. The off-diagonal quadratic action pairs \(y\) with \(F(x,w)\) by the sum of the component cross pairings, with the opposite block its formal parity transpose. The pairing is jointly continuous by Cauchy-Schwarz, and its normal derivative is regular. The action uses the continuous dual without identifying it with the field space. The gauge operator is zero, so its **actual image and its closure are both zero**. The charge maps act componentwise, continuously in each seminorm, and commute with the tail transition. Together with \(J_\pm Q_{L,\pm}=Q_{V,\pm}J_\pm\) this proves Ward invariance and strict full-algebra closure for arbitrary admissible sequences. Neither proof uses an Euler equation.

## Exact image and boundary calculation

The continuous moment \(\mu_z(b)=\sum_{n\ge0}z^{-n}b_n\) has \(\mu_z E_0=1\). The right-shift difference is injective and has **actual** range \(\ker\mu_z\), not just dense range in that hyperplane. For \(\mu_z(b)=0\) its unique solution is
\[
 w_n=-\sum_{k>n}z^{n-k}b_k.
\]
This recurrence gives \(T_zw=b\), including at slot zero by the moment condition. Its inverse on the hyperplane is continuous: after weighting by \(e^{cn}\) the sum over positive increments is bounded by convolution with \((|z|^{-j}e^{-cj})_{j\ge1}\), summable for large enough \(c\) on a common small chart. Those seminorms also control every smaller one. Thus if this difference were used as a gauge map in a separate quotient design, its actual image would already be closed, unlike the square-summable trial. The quotient would simply be the finite, charge-equivariant moment \(V\). It is not a gauge of the displayed kinetic, which does not annihilate those directions.

The transpose difference, applied to **fields** in \(Y\), is \(D_zy=(y_n-zy_{n+1})_n\). On rapid sequences it is an isomorphism:
\[
 (D_z^{-1}g)_n=\sum_{k\ge n}z^{k-n}g_k .
\]
The same bound holds with \(|z|^je^{-cj}\). Its homogeneous sequences \(y_n=z^{-n}h\) are present in the continuous dual of the fast tail but not in the fast field space unless \(h=0\). The displayed series are actual inverses on their stated domains, not limits of changing finite-section boundary conditions.

The right Euler equation gives \(F(x,w)=0\). Applying the moment gives \(Jx=0\), then \(w=0\). The opposite Euler equation gives \(D_zy=0\) and \(J^\vee y_0=0\), with \(J^\vee\) denoting the head transpose using the cross pairing. This has only the zero fast field. Thus there are no nonshell Euler modes; at null there is exactly one active simple, \(\ker J(0)\), at each sign. The transverse kinetic derivative on these two actual Euler kernels is zero: both kernels lie in \(X\) and the action has no \(X\)-\(X\) block. Nullity \(128\mid128\) alone has not restored propagation.

## Source test and what the boundary repair costs

For an inhomogeneous right equation \(F(x,w)=b\), the head component obeys \(Jx=\mu_z(b)\). A zeroth-slot tail source can therefore produce a formal \(1/s\) in the weighted head component of \(x\). This one-sided response is **not** the inverse of a paired physical wave. The other equation with source \((a,g)\) requires
\[
 y=D_z^{-1}g,\qquad a=J^\vee\bigl((D_z^{-1}g)_0\bigr).
\]
In particular no nonzero head-only source is solvable even at \(s\ne0\). For a regular rapid \(g(s)\) the limit of a compatible \(a(s)\) annihilates \(\ker J(0)\). Thus the natural rapidly decreasing source contract does not have a nonshell inverse, and restricting to its solvable part loses the independent old dual source. No genuine old readout is claimed in this trial.

One can admit just the finite boundary family at each sign while keeping the \(X\) completion unchanged. In fixed coordinates this means replacing \(Y=E(V)\) by \(E(V)\oplus V\) and evaluating its fields as \(y_n+z^{-n}h\). The series in the action still converge, and charge closure and Ward invariance are unchanged. The pairing on \((y,h)\) and \((x,w)\) becomes, suppressing the chart signs,
\[
 B(y_0+h,Jx)+\sum_n B(y_n,(T_zw)_n).
\]
The change of variables \(h'=h+y_0\) is continuous and regular. It splits the tail from the finite \(J\) head. The tail has no Euler modes: \(T_z\) is injective and \(D_z\) is invertible on its fast fields. The head now has both \(\ker J(0)\) and the opposite \(\ker J^\vee(0)\). They pair with coefficient one under the derivative, since \(\dot J\) sends weighted top to missing top. The resulting wave crossing is nondegenerate but has rank \(256\mid256\), not \(128\mid128\). Neither calculation uses a spurious last-slot null vector of a truncated matrix.

## What failed and what remains open

An infinite directional module is not a finite algebraic vector bundle; one cannot take the finite proof's generic lengths or identify its regular paired dual merely from countably many component copies. Here the directional exterior contracting homotopies still act componentwise and continuously on every seminorm wherever a chosen directional coordinate is nonzero, so the raw repeated exterior tail adds no directional cohomology there. The **specific** departure is instead in the kinetic pairing: cokernel functionals of the right difference need not be representable by opposite admissible fields. That departure gives an unpaired kernel, not a physical evasion of the finite argument. The finite boundary repair reduces explicitly to the already paired finite head.

A viable alternative would have to supply a different coupling and paired source contract admitting an old dual source with a nonzero ordinary crossing, without a second null simple or a hidden Euler sector. It would also need actual gauge closure on all admissible sequences and Lorentz transport off the two normal curves. The present calculation supplies none of those missing pieces. There is no reason to run a larger component search for this candidate.
