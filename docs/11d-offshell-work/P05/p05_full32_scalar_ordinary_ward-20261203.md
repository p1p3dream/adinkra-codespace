# Ordinary-type Ward invariant factors on the scalar normal trait

On the two ordinary-type active-Clifford and Spin(9) multiplicities of the full paired scalar \(120\) isotype, the Berezin-normalized opposite Ward block has an exact primitive-basis diagonal
\[
 \operatorname{diag}(s^{24},-s^{20}).
\]
The invariant factors have orders \(20,24\) on the ramified trait \(p(s)=k+s^4\ell\), or \(5,6\) in the invariant normal parameter \(u=s^4\). This decides that block, not the actual field/gauge/Euler problem.

## Independent degree-14 phase

Use the adapted real Clifford modes \(e_j,f_j\) of the [normal-pair test](p05_full32_scalar_normal_pair-20261203.md). The right degree-14 copy in the right \(84\) sector is obtained from the degree-2 copy by right multiplication with \(S_f=f_0\cdots f_{15}\). There is no further phase because the pinned reflection sign is \(+1\) on this right sector. The old-type intertwiner uses the \(84\) inside the **left spectator** spinor. Independently, the four archived transverse plane matrices on the \(f\)-space give the skew generator with coefficients \(1,2,4,8\). Its Pfaffian in the integral adapted frame is \(2027025>0\), which fixes the orientation of the eight positive-frequency torus planes. The doubled highest \(84\) weight \((2,2,2,0)\) occurs in occupation number 4 in that polarization. Hence the oriented spectator volume \(S_f\) has eigenvalue \(+1\) on the left spectator \(84\). The compact spin decomposition has the \(44\) and \(84\) in the same chirality and the \(128\) opposite; a \(44\) weight cannot supply \((2,2,2,0)\) and the \(128\) weights are half-integral.

Let \(X_2\) be the degree-2 ordinary-type intertwiner with its range in that spectator \(84\) (tensored with the active factor), normalized in the positive PBW coefficient norm for a unit active vector. Set \(X_{14}=X_2 S_f\). For any rest PBW word \(A\) with \(r\) radical indices,
\[
 \operatorname{tr}(A^\dagger X_{14})
 =\operatorname{tr}(S_f A^\dagger X_2)
 =(-1)^r\operatorname{tr}(A^\dagger S_f X_2)
 =(-1)^r\operatorname{tr}(A^\dagger X_2).
\]
Here \(S_f\) commutes with the active volume algebra and changes sign through each radical generator. This verifies the relative sign on every radical degree, not just on the leading two symbols.

## Actual primitive frames and factors

Use the [exact filtration](p05_full32_scalar_physical_filtration-20261203.json): the degree-2 right copy has no reduced ordinary-type symbol in radical degrees zero or one, and its first even and odd symbols are in degrees 2 and 3. The gamma-trace row reductions certify nonzero reduced symbols in both degrees. The combinations
\[
 W_2=(X_2+X_{14})/\sqrt2,\qquad W_3=(X_2-X_{14})/\sqrt2
\]
therefore have leading radical degrees \(2,3\), respectively. Their initial classes are independent since they live in different radical-degree subspaces. Dividing \(D_sW_r\) by \(s^{2r}\) gives primitive regular lifts that span the saturated two-copy ordinary-type lattice: a negative Laurent combination cannot have its leading coefficient cancel between these independent initial classes. The opposite lifts \(s^{-2r}D_s E\overline{W_r}\) are primitive for the same reason, since coefficient conjugation in the real PBW frame and \(E\) both preserve radical degree. The overline here is conjugation of the actual real PBW basis, not bare conjugation of a chiral occupation basis.

At rest \(X_2\) and \(X_{14}\) are orthogonal with equal positive norms, and \(G\) exchanges them. Thus the rest Ward block between \(E\overline W\) and \(W\) is exactly \(\operatorname{diag}(1,-1)\) for a unit active vector, since \(K_+=EG\) and \(E^T E=1\). This calculation also applies to a full orthonormal active frame, with the corresponding opposite dual frame. Normal transport contributes \(s^{32}\), fixed by the bare top Berezin normalization, and the two primitive lift exponents for each diagonal are \(s^{-4r}\). All cross terms vanish exactly, so the factors follow without a leading-symbol rank inference. The checker binds the filtration, checks the compact phase with the literal Clifford archive, and checks the radical volume commutation signs.

## Physical scope

With this normalization both ordinary-type rows have zero constant and first normal pairing. A common multiplicative factor \(u^m\) shifts both invariant-factor orders by \(m\), preserving their separation by one. The shift \(u^{-5}\) would make this block have orders \(0,1\), but requires a separate whole-lattice regularity and Ward check before it defines a kinetic. No such factor has been inserted. Even if that shift were regular, this block test would not determine other sectors, the actual gauge image, or the ordinary source and wave comparison. A bare zero of the kinetic is not a demonstrated propagating pole.

Replay with NumPy:

    out=$(mktemp)
    python3 scripts/offshell11/p05_full32_scalar_ordinary_ward.py > "$out"
    cmp "$out" docs/11d-offshell-work/P05/p05_full32_scalar_ordinary_ward-20261203.json

Receipt SHA-256: 76ed3d50bfc5e4e6c5fd03f138412a8a604bc11e78563d15af4d09fd9c8a0efc.
