# Bounded normal-trait bilinear test on the paired scalar isotype

With the fixed Berezin normalization, the paired symbol has no pole on the **individual** \(84\) and \(36\) right-reflection sectors, on their actual regular source lifts. On an explicit primitive pair in each sector the value is exactly \(s^{32}/32768\), and the same value holds on the active charge-descendant pair with the Ward sign. This is order eight in \(s^4\), not a first-normal crossing on those particular classes. No assertion about the mixed-sector lattice or the physical Euler kernel follows.

## Fixing the scale in the ordinary scalar frame

Use the archive time and first-space translation matrices \(I,-T\), \(T=J\gamma_1\). Take \(k=(e_0-e_1)/2\), \(\ell=(e_0+e_1)/2\) and \(p(s)=k+s^4\ell\). In the pinned decomposition of real charges the Gram is \(1\) on the sixteen \(T=+1\) active modes and \(s^4\) on the sixteen \(T=-1\) radical modes. Thus the raw monomial transport \(D_s\) has per-theta weights \(0,2\), respectively. On the normalized opposite PBW frames both transports are given by this same diagonal scaling, after the constant sign from \(q_I(-p)\cdot1\). The adapted orthonormal order (all active \(e_i\), then radical \(f_i=Je_i\)) has positive orientation in the raw charge archive.

Write \(\mathcal B\) for the fixed opposite-momentum Berezin pairing with the raw top coefficient set to one. The normalized rest form was \(K_{\rm rest}=E G\), with \(E_d=(-1)^{d(d+1)/2}\) and \(G\) the actual off-diagonal exchange. Let \(\omega\) be the unit Clifford volume of the 32 oriented rest modes. The rest negative PBW word differs from the opposite raw monomial by \((-1)^d\). The wedge complement sign for a word \(I\) of degree \(d\) is \((-1)^{\sum I-d(d-1)/2}\). Combining the two signs gives exactly \(\mathcal B_{\rm rest}=E R_\omega\), where \(R\) denotes right multiplication. Consequently the rest Berezin symbol is \(H_{\rm rest}=R_\omega G\). Define its normal transport by
\[
 H_s=D_s H_{\rm rest} D_s^{-1},\qquad K_s=\mathcal B H_s .
\]
This fixes the common Ward scalar: no extra normal factor multiplies \(K_s\). In particular \(\mathcal B(D_s y,D_s x)=s^{32}\mathcal B_{\rm rest}(y,x)\), not \(\mathcal B_{\rm rest}(y,x)\). The alternative dual-vector transport of \(K\) without this determinant would be a different singular scalar normalization.

## Per-sector factorization

Set \(S_e=e_0\cdots e_{15}\), \(S_f=f_0\cdots f_{15}\) in the adapted charge labels. They square to 1 and \(\omega=S_e S_f\). On an individual right-reflection eigensector with sign \(\eta\), the actual normalizer calculation gives \(G=\eta R_{S_f}\), with \(\eta=+1\) for the transverse three-form \(84\) and \(-1\) for the \(36\) carrying the reflected vector index. Therefore
\[
 H_{\rm rest}=\eta R_{\omega S_f}=\eta R_{S_e}.
\]
Right multiplication by \(S_e\) changes only active PBW occupations and preserves radical degree. It commutes with \(D_s\) on raw words. Thus on each individual sector the normal symbol is the restriction of the fixed integral operator \(\eta R_{S_e}\), even on regular lifts that need Laurent coefficients in a transported sector frame. No moving-frame pole is used to infer regularity.

The conclusion does not extend automatically to their sum. The two regular sector lattices might not split the saturation of the generic two-sector sum. A cancellation across the two sectors could occur before the opposite signs \(\eta\) are applied. That is a separate gluing test.

## Primitive lifts and fixed coefficients

Choose ordered unit spatial polarizations \(v=e^{234}\) for \(84\) and \(v=e^{123}\) for \(36\) in the spatial vector indices. Let \(u=U_2(v)\) and \(Ru=U_{14}(v)\) in the pinned right Fock model. The literal three-gamma matrix gives norm one and eight degree-two occupations on each of these two \(u\)'s. In the matrix-algebra model for the scalar take
\[
 x=P_u+P_{Ru},\qquad y=E G x .
\]
The real orthogonal rank-two projector \(x\) uses only that right sector; its opposite partner lies in the opposite isotype. The coefficient of the empty PBW word in \(x\), and that of the full oriented volume word in \(x\), are both \(2/2^{16}\) by normalized trace (the two Fock vectors are even). The opposite partner \(y\) has coefficient \(\eta\,2/2^{16}\) on the active volume word. Neither word used to show primitivity has any radical occupation. Hence \(D_s x,D_s y\) are actual regular lifts with nonzero specializations, not lifts divided by an unverified frame denominator.

For the first adapted active charge \(q=e_0\), take \(x'=Q_+(q)x\) and \(y'=E G x'\). The Ward identity gives \(y'=-Q_-(q)y\) on this even pair. The active charge is unscaled on the normal trait. The same two primitive coefficients now appear on \(q\) and \(q S_e\), respectively. The rest evaluation for either pair is
\[
 y^T K_{\rm rest}x=\|x\|_{\rm PBW}^2=2/2^{16},\qquad
 (y')^T K_{\rm rest}x'=\|x'\|_{\rm PBW}^2=2/2^{16}.
\]
The equality of norms uses \(q^2=1\) and the isometric rest reversion and exchange. Transport with the fixed Berezin determinant gives exactly \(s^{32}/32768\) in all four cases. Any new common multiplier \(s^m\) shifts all four valuations to \(32+m\); none is inserted here. To engineer a simple crossing on these classes by a pole factor \(s^{-28}\) would require an independent regularity test on the whole saturated source.

The checked lifts are right-reflection-sector controls, not identified ordinary physical polarizations or an Euler kernel census. The next necessary test is mixed-sector gluing or, with a pinned physical section, evaluation of the kinetic and its first normal pairing on the actual physical quotient.

Replay with NumPy from the repository root:

    out=$(mktemp)
    python3 scripts/offshell11/p05_full32_scalar_normal_pair.py > "$out"
    cmp "$out" docs/11d-offshell-work/P05/p05_full32_scalar_normal_pair-20261203.json

Receipt SHA-256: bd71c206647d051f2e4927d6def9c68c7d034df2ee76e020b77f1db1e485cd1b.
