# Odd depth-seven selection and the even/odd deletion test

The archived odd symmetric panel reconstructs a genuine real depth-seven orbit in the **full** cubic envelope. No nonzero member survives as a vector of the carrier with the other \(120\) deleted. In addition, an odd vector cannot cancel a deleted-copy obstruction from an even vector, since the deletion commutes with actual radical-volume conjugation. This last separation does not require the even vector to belong to the symmetric orbit.

## Conjugation commutes with selection

Write \(A(Y)=S_fYS_f\) in the fixed scalar PBW frame. The actual left and right volume squares are one. Active Clifford modes are fixed and the radical modes change sign, so \(A\) acts by \((-1)^r\) on a raw word of radical degree \(r\) and commutes with the normal-trait scaling. On the right degree \(2/14\) isotype the normalized \(S_f\) acts by \(X\tau\), where \(\tau\) is the real spatial reflection on the \(120\). Both exchange selectors \(P_\pm\) therefore commute with \(S_f\). For the deleted projection \(D(Y)=Y P_-\),
\[
 A(D(Y))=S_fY P_-S_f=S_fYS_f P_-=D(A(Y)).
\]
Thus \(D(Y_{\rm even})\) and \(D(Y_{\rm odd})\) lie in distinct eigenspaces. If their sum vanishes, both vanish separately. The argument also works on the transported, valued trait because \(A\) preserves radical degree. It is neither a rank claim about the entire even kernel nor a replay of that calculation.

## Real literal odd lift

Use the fixed Schmidt frame and notation of the [literal reconstruction](p05_full32_scalar_depth6_orbit-20261203.md) only as input. The archived odd symmetric panel has coefficients \((-220,55,-10,1)\). For a low right word \(K\), undo the Clifford square sign to obtain actual column coefficients \((-220,55,10,-1)\). Form \(X_0(u,\psi)\) with these columns in that frame and set
\[
 X_{\rm odd}=\tfrac i2(X_0-S_fX_0S_f).
\]
The \(i\) is necessary for reality: ordinary coefficient conjugation reverses this factor and conjugation by \(S_f\) reverses the difference. Dropping \(i\) would give an anti-real operator in the scalar Majorana frame.

For odd \(r\), the lifted coefficient on active word \(A\) and radical word \(I\) is the archived sign-panel value times the common nonzero phase \(i(-i)^r\) and \(u^T a_A a_I\psi/(16\cdot65536)\). The phase follows from the Schmidt expression for \(b_I^\dagger\) and the Clifford sandwich, and has no remaining input-column sign. The exact sums at \(r=1,3,\ldots,15\) are \(0,0,0,-64,-256,-640,-1280,-2240\). Varying the active word at a fixed \(I\) of size seven detects every parameter tensor because \(a_I\) is invertible. The full reconstructed parameter span has dimension \(65{,}536\), and every nonzero member has depth seven with an injective initial map.

## Neither real copy may be deleted

On a right degree-two vector \(v\) of spatial-reflection sign \(\eta\), evaluate the odd lift on the selected combination \(v+\lambda S_f\tau v\), where \(\lambda=\pm1\) is the real \(X\) selection. Its spectator factor is proportional to
\[
 A_v(1-\lambda\eta P),\qquad A_v=\sum_K v_K a_K .
\]
Here \(P\) is spectator volume, and the sign is the opposite of the even lift because the degree-14 columns enter with a minus sign. It selects the spectator half \(\sigma=-\lambda\eta\). The \(36\) right sector gives all infinitesimal Spin(9) generators; the \(84\) gives the triples whose brackets generate those generators. These are the literal Clifford actions already bound by the earlier frame receipt. Neither family has a common kernel on either spectator half, since the compact spectator is \(44\oplus84\oplus128\) without an invariant vector. The two \(\eta\) choices cover the two halves for either \(\lambda\). Thus the projection to either real \(120\) is injective on the reconstructed odd orbit and has rank \(65{,}536\). In particular the \(-X\) projection cannot vanish on any nonzero member.

The degree-zero test states \(P_+(1)\) and \(P_+(S_f)\) are fixed by \(A\). The opposite reversion preserves \(A\)-parity, and the rest PBW trace pairs the two parity eigenspaces orthogonally. Consequently both of those paired control entries against this odd orbit vanish **identically**. The apparent degree-based \(s^{-2}\) pole against either control after a common \(s^{-20}\) shift does not arise from this orbit. Other odd rows and other carrier selections are not certified.

Replay with NumPy:

    out=$(mktemp)
    python3 scripts/offshell11/p05_full32_scalar_odd_depth7_orbit.py > "$out"
    cmp "$out" docs/11d-offshell-work/P05/p05_full32_scalar_odd_depth7_orbit-20261203.json

Receipt SHA-256: 48e47b407123c2b4b434687983402c5fe07f72b38d88d6c2bc822b2afc50cd1f.
