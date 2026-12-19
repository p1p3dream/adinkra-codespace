# P05: direct pure-time return checks on the 260-slot carrier

Use the [constant covariant quotient](p05_doublet_carrier_image_quotient-20261202.md) with its explicit 92-dimensional kernel, its conjugate opposite sign, and its dual inclusion. That certificate already proves external covariance, polynomial gauge descent and the raw polynomial \(B\leftarrow\mathrm{dual}\) Ward identity. This follow-up tests actual re-extended \(P_i\) returns, not another quotient or fit.

Let \(E\) collect all 256 columns of the actual form Euler image at \(e_0\) and put \(L=(\pi E)_{\rm left}^{-1}\), a constant left inverse of the injected image. The saved time section is \(J=EL\). For each of the eight charges use the saved full return values on the form slots,
\[
 \Psi_{ik}=\binom{-V_iF_k^U}{C_{ik}},
 \qquad
 P'_i=[\Psi_{i0}\mid\cdots\mid\Psi_{i7}]L .
\]
This builds the \(556\times260\) return directly from the saved correction. The exact check verifies \(L\pi E=I\), matches the stored \(J\), and checks all 64 ordered identities \(P'_i\pi E_k|_U=\Psi_{ik}\), coefficient by coefficient in both auxiliary factors.

With the same even Hessian \(H=\left(\begin{smallmatrix}G&I\\I&0\end{smallmatrix}\right)\) and \(D_i=(V_i,0)\), all **36 restored even mixed equations** hold on the full 44 ordinary bosons. The Ward-linked old-fermion-to-dual output is tested without projecting onto the Euler image:
\[
 (P'_i)^\dagger H D_j+(P'_j)^\dagger H D_i .
\]
Omitting the factor two for a square, all **36 raw \(260\times80\) blocks** vanish exactly, including the quotient directions outside the injected Euler image. This is 748,800 scalar cells on one signed block; the opposite block is its conjugate.

These are pure-time checks for the image-preserving re-extension. They do not decide the distinct active-auxiliary-to-dual blocks or provide full closure or finite-tilt continuation. No new Gram, \(P\), or auxiliary roster was fitted.

[Checker](../../../scripts/offshell11/p05_doublet_carrier_image_quotient_returns.py) · [Exact compressed return receipt](p05_doublet_carrier_image_quotient_returns-20261202.json).
