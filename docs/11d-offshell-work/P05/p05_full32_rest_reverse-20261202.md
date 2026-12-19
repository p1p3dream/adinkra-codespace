# Full-32 ordinary reverse tensor and kinetic Ward pairing

The reverse tensor is the archived component law, independently reconstructed on the raw fields and then restricted to the timelike gauge quotient. In the [forward conventions](p05_full32_rest_forward-20261202.md), for \(i<j<k\),
\[
\begin{aligned}
 (B(q)\psi)_{ij}&=q^TC(\gamma_j\psi_i+\gamma_i\psi_j),\\
 (B(q)\psi)_{ijk}&=q^TC(-\gamma_j\gamma_k\psi_i+\gamma_i\gamma_k\psi_j-\gamma_i\gamma_j\psi_k).
\end{aligned}
\]
The metric diagonal uses \(i=j\). The formula is momentum independent. On raw fields include the lowered time matrix \(-J\); \(\psi_0\) has zero spatial output.

Use the positive spatial reference norms: Frobenius on \(h\), ordered wedge on \(A\), and Euclidean vector-spinor. In particular \(\|E(u)\|^2=10\|u\|^2\). For a forward basis tensor \(T(q)\), the dual tensor at reverse charge \(q\) is \(T(\bar q)^\dagger\), so reverse remains linear in charge and its chirality is opposite that in the forward table. The reverse coefficients in forward row order are \(2,-2,-3/10,1\). The ratios to the forward coefficients are \(4,4,-18,2\).

The ratios follow from the signed rest kinetic weights \(G_B=(-9/4,1/4,1/2)\) on metric trace, traceless metric and three-form, and \(G_F=(-9,1)\) on embedded spinor trace and traceless vector-spinor. The independent archive check matches 2,601,984 raw reverse entries, 1,792,000 spatial reverse entries in the dual basis, and 1,792,000 spatial forward entries. The integer Ward identity on the actual raw fields is \(6(4G_B)B=4\,\mathrm{FB6}^TG_F\). More explicitly \(B(t)=B\), \(F(t)=tF\), \(K_B(t)=t^2G_B\), \(K_F(t)=tG_F\); then
\[
 K_B(t)B(t)+F(-t)^T K_F(t)=0,\qquad
 K_F(t)F(t)-B(-t)^T K_B(t)=0 .
\]
Both Ward blocks were checked on all 2,601,984 raw cells at each sign. No Euler quotient or auxiliary closure was used.

## Finite common-readout test

For fixed embeddings \(I_B,I_F\), with oscillator forward and reverse matrices \(C_q,D_q\) in the reduced multiplicity spaces, solve the linear equations
\[
 R_B I_B=1,\quad R_F I_F=1,\quad
 R_F C_q I_B=F(q),\quad R_B D_q I_F=B(q).
\]
Repeated uses of an old type use the same readout row. For one invariant pairing, test instead Hermitian blocks \(H_B,H_F\) satisfying
\[
 I_B^\dagger H_B I_B=G_B,\quad I_F^\dagger H_F I_F=G_F,\quad
 I_F^\dagger H_F C_q I_B=G_F F(q),\quad
 H_B D_q=C_{\bar q}^\dagger H_F .
\]
At fixed embeddings this is linear, followed by nondegeneracy. Put \(R_\pi=G_\pi^{-1}I_\pi^\dagger H_\pi\); reverse compatibility follows by both Ward identities. Arbitrary left inverses alone do not supply this pairing. On the standard same-sign self-adjoint oscillator twisted by one irreducible \(120\), a Hermitian Ward form in the combined compact and charge commutant must be scalar, hence definite if nondegenerate. It cannot give the ordinary mixed-sign pullbacks. This does not exclude a different paired-fibre identification.

Replay with NumPy:

    out=$(mktemp)
    python3 scripts/offshell11/p05_full32_rest_reverse.py > "$out"
    cmp "$out" docs/11d-offshell-work/P05/p05_full32_rest_reverse-20261202.json

Receipt SHA-256: 4f5c97b48164a1650f7c14d0a99c0cd5711682c562fedcae04af21987be6cd4a.
