# The depth-six scalar orbit pairs through the positive 120, but needs both copies

The reconstructed depth-six orbit in the full right-degree \(0,1,2,3\) and complementary envelope gives a nonzero opposite primitive pairing through the **literal** \(+X\) positive \(120\). For an explicit real unit control the normalized value against either \(P_+(1)\) or \(P_+(S_f)\) is
\[
 -\frac{63}{65536}s^{20}
\]
before any common kinetic scalar. However, **no nonzero vector of this orbit belongs to the envelope with the other \(120\) removed**. Both right \(120\) projections are injective on this orbit. Projecting the displayed witness to the positive \(120\) alone gives depth zero, not six.

## Literal lift of the sign panel

In the adapted real active Clifford frame write \(a_i\) for the sixteen real symmetric generator matrices on the 256-dimensional active simple and \(P=a_0\cdots a_{15}\) for its volume. Use the compatible Schmidt frame of the left scalar oscillator, in which the active generators are \(a_i\otimes1\) and the radical generators are \(P\otimes b_i\), with \(b_i^T=iPa_i\). The normalized Fock vacuum is the Schmidt identity divided by 16, and the normalized degree-\(d\) word \(v_K\) is the Schmidt matrix \(a_K/16\). This follows by applying the creation operator to the identity and then to each ordered word. The radical volume is \(S_f=1\otimes P\). In this frame the real structure is \(S_f\) followed by coefficient conjugation.

With parameter vectors \(u,\psi\) in the two 256-dimensional factors, put
\[
 X_0(u,\psi)=\sum_{|K|\le3}d_{|K|}\,|u\otimes a_K\psi\rangle\langle v_K|,
 \qquad X(u,\psi)=\tfrac12(X_0+S_f X_0 S_f) .
\]
The column coefficients are \(d=(-352,77,12,-1)\), not the sign-panel coefficients \(c=(-352,77,-12,1)\): \(a_K^2=(-1)^{|K|(|K|-1)/2}\) undoes the Clifford word sign. The adjoint average removes odd radical degrees and preserves the real lifts for real \(u,\psi\). For a radical word \(I\) with even degree \(r\) and an active word \(A\), the coefficient is
\[
 \frac{i^r}{16\cdot65536}\;u^T a_A a_I\psi
 \sum_{d=0}^{3}c_d \sum_j(-1)^j{r\choose j}{16-r\choose d-j}.
\]
The sum in even grades \(0,2,\ldots,16\) is \(0,0,0,-64,-256,-640,-1280,-2240,-3584\). At any fixed \(I\) of degree six, varying \(A\) sees every coefficient of the parameter tensor in the active matrix algebra, since \(a_I\) is invertible. This proves that the linear span of the reconstructed orbit has dimension \(256^2=65{,}536\) and that its radical-degree-six initial map is injective. In particular every nonzero member is a primitive depth-six lift after multiplication by \(s^{-12}\) on the normal trait. This is not the dimension of the full low-degree envelope.

## Pairing through the actual positive copy

On the right degree-two frame the literal Clifford three-form map \(\phi\) satisfies \(\phi\phi^\dagger=8I\). The spatial reflection \(\tau\) acts as \(+1\) on \(84\) and \(-1\) on \(36\). The checker computes \(\tau=\phi^\dagger\operatorname{diag}(+1_{84},-1_{36})\phi/8\) from the archived gammas in the same creation modes, and multiplies its 120-by-120 bivector coefficients in the Clifford algebra. The result is
\[
 \sum_{|K|=2}a_{\tau K}a_K=-48I .
\]
In the same frame \(\sum a_K^2=-120I\). The selected right vectors are \((v+S_f\tau v)/\sqrt2\) for degree-two \(v\). Taking real \(u=\psi\) to be any unit vector of spectator-volume sign \(\sigma\) gives the literal rest traces
\[
 \operatorname{tr}(P_+ X)=-\frac{6}{16}(120+48\sigma),
 \quad
 \operatorname{tr}(S_fP_+ X)=-\frac{6}{16}(48+120\sigma).
\]
For \(\sigma=+1\), both traces are \(-63\). Use \(E X\) as the opposite PBW partner under the same reversion and reality conventions. The fixed bare Berezin determinant contributes \(s^{32}\), the depth-six partner contributes \(s^{-12}\), and the degree-zero positive input contributes no denominator. Normalized scalar trace divides by \(65536\). This gives the stated nonzero valuation \(s^{20}\) on actual primitive lifts in the full envelope. After the particular common scalar \(s^{-20}\) the entry is a unit there. No full pairing regularity or wave claim for that enlarged carrier is made.

## Why the other right 120 is essential to this witness

For \(v\) in a reflection sector of sign \(\eta\), set \(A_v=\sum v_K a_K\). The projection of \(X\) to the selected right \(120\) copy, evaluated on \(v+S_f\tau v\), is proportional to \(A_v(1+\eta P)\) acting on the spectator parameter. The other real copy uses \(A_v(1-\eta P)\). This also holds for arbitrary parameter tensors, not just decomposable \(u\otimes\psi\).

The literal three-gamma rows in the adapted modes give real triple products of the nine transverse Clifford generators on the \(84\), and imaginary double products on the \(36\). On the spectator simple the corresponding bivector action of the \(36\) is the full infinitesimal Spin(9) action, with no common kernel on \(44\oplus84\oplus128\). The \(84\) has no common kernel either: commutators of transverse triples sharing two axes generate every transverse bivector, checked for all 36 pairs. Since both operators preserve spectator chirality, each projection is injective on both relevant spectator halves, matching \(\sigma\) with \(\eta=\sigma\) for \(+X\) and \(\eta=-\sigma\) for \(-X\). The projected image ranks are both \(65{,}536\).

Consequently deleting the other \(120\) from this specific orbit cannot preserve any nonzero depth-six witness. For the displayed control the \(+X\) projection itself has nonzero empty-word coefficient, so it is depth zero. This separates a unit entry visible *through* a selected positive support in the full envelope from an actual depth-six element *in* the one-\(120\) carrier. It does not rule out constructing a different orbit on a different selected carrier.

Replay with NumPy:

    out=$(mktemp)
    python3 scripts/offshell11/p05_full32_scalar_depth6_orbit.py > "$out"
    cmp "$out" docs/11d-offshell-work/P05/p05_full32_scalar_depth6_orbit-20261203.json

Receipt SHA-256: 05f4a6dc9f75ac6046f684247e3cdbbeb786fb4f84b85426d78aa842d1d7b9d9.
