# A bilateral single-defect shift gives a transfer pole, not a site-paired Lorentz wave

On the fixed unramified null trait, the componentwise bilateral shift with weighted \(L\) sites to the left and regular \(V\) sites to the right is a strict 32-charge **transfer map**. It is boundedly invertible off the shell and has exactly one active simple in its kernel and cokernel at the interface, with the identity normal crossing. It cannot be made a formally opposite-self-paired kinetic by a perfect integral site-permuting Ward reference for the same two right-shift transfers. Nor can an integral site-permuting boost transport its right shift to the backward shift needed by a diagonal pairing. This is a scoped statement about the specified local chain and class of identifications.

## Exact transfer and pole

Use the archived active simple \(S_{\rm a}\) of dimension \(128\mid128\) and the sixteen radical exterior directions at both momentum signs. The regular module \(V_\pm\) has radical operations \(\iota_i\pm\delta\varepsilon_i\) with the active grading in the tensor product. The weighted module \(L_\pm\) scales the top radical word by \(\delta\); its inclusion \(J_\pm:L_\pm\to V_\pm\) is 1 off the top and \(\delta\) on the top. On \(L_\pm\), contraction from the top gains a factor \(\delta\); the wedge into the top loses its factor \(\delta\). Thus both complete charge systems and the intertwiner are regular at zero. The actual Clifford identities hold on \(L\) either directly by these coefficients or by equality on the nonnull open and regularity. A sign of a unit in the choice of \(\delta\) has no bearing on the zero-order statements.

Set \(M_{n,\pm}=L_\pm\) for \(n<0\) and \(M_{n,\pm}=V_\pm\) for \(n\ge0\). On the fixed coefficient \(\ell^2\) spaces define
\[
 (T_\pm x)_{n+1}=D_{n,\pm}x_n,\qquad
 D_{n,\pm}=I\ (n\ne -1),\quad D_{-1,\pm}=J_\pm .
\]
Every link intertwines all charges. The tail is not a finite truncation and has no terminal kernel. With orthonormal fixed coefficient bases, inversion for \(\delta\ne0\) is
\[
 (T_\pm^{-1}y)_n=D_{n,\pm}^{-1}y_{n+1},\qquad
 \|T_\pm^{-1}\|=\max(1,|\delta|^{-1}).
\]
This is two-sided, with a single finite-rank \(1/\delta\) term from the top radical block.

At zero the kernel is the weighted top at site \(-1\), the missing row representing the cokernel is the regular top at site \(0\), and the range is closed. Each defect space is \(128\mid128\), giving Fredholm index zero. Radical charges annihilate the kernel because contraction out of the weighted top carries \(\delta\); they annihilate the induced cokernel because contraction of the regular top lands in the range. The derivative of \(J\) is the identity between those top blocks, giving a nondegenerate **kernel-to-cokernel transfer** of total rank 256. It is not yet an opposite Euler kinetic or a paired physical source residue. In the same coefficient frame, \(T(0)\) on the top block is a backward unilateral shift on the negative half and a forward unilateral shift on the positive half. In particular zero is not an isolated spectral point of that endomorphism.

## The site-pairing obstruction

Suppose a perfect regular Ward reference \(B_+\) pairs each plus site \(n\) with exactly one minus site \(\pi(n)\), by an invertible coefficient block regular at zero. Its formally opposite reference \(B_-\) pairs sites by the inverse permutation. If \(K_+=B_+T_+\) and \(K_-=B_-T_-\), then at nonzero \(\delta\) all shift links are invertible. The support of \(K_+\) in column \(n\) is row \(\pi(n+1)\). The support of \(K_-^T\) in the same column is row \(\pi(n)-1\). Parity signs do not change support. Therefore formal opposition would require
\[
 \pi(n+1)=\pi(n)-1,\qquad \pi(n)=c-n .
\]
Every such reflection sends infinitely many left \(L\) sites to right \(V\) sites. But an invertible regular Ward block from \(L_+\) to the dual of \(V_-\) is impossible already at \(\delta=0\). The product of the sixteen radical charges has rank zero on \(L_+\) at zero and rank \(256\) on \(V_-\), and retains rank \(256\) on the paired dual action. On \(L\) the top is killed, and any wedge from degree 15 into the top also ends further products; a chain of sixteen pure contractions is impossible. On \(V\) the sixteen contractions send the top onto the vacuum tensored with the full active simple. A perfect Ward block would intertwine these products and preserve rank. This obstruction is independent of sitewise spin or parity phases.

The same support issue arises if a diagonal reference is used and one tries to produce its required backward opposite shift by an actual integral site-permuting boost. A permutation intertwining right and left shifts must be a reflection. An integral charge intertwiner across swapped \(L,V\) sites again contradicts the rank of the radical product. An integral boost intertwining the two actual right shifts would instead act by a translation, and the unique singular link forces it to fix the interface. These statements do not exclude an identification that mixes sites nonlocally, a nonperfect reference with additional singular structure, or a changed transfer. Those would need their own domain, Ward and actual source-pairing tests.

The checker verifies both signs of the weighted intertwiner and brackets, the kernel and derivative for a four-radical head control, and the site/reflection arithmetic. The bilateral inverse and closed range follow from the exact reindexing above, not from a finite chain.

Replay:

    out=$(mktemp)
    python3 scripts/offshell11/p05_full32_bilateral_single_defect.py > "$out"
    cmp "$out" docs/11d-offshell-work/P05/p05_full32_bilateral_single_defect-20261203.json

Receipt SHA-256: acc579b1f77c1054a2422697dfaa9c112d5888267a57f23071ccaa44e527badd.
