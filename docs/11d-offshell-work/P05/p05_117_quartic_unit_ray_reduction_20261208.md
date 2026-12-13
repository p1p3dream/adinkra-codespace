# Quartic unit-ray scalar: eliminating the antifield circuit from the read

Fix the requested unit p, unit transverse three-form a and v=p-flat wedge a. Let t=t(p). Put B_j=pi Phi_(equation,j)(p)a^# and X_j=pi Phi_(field,j)(p)a, both from the actual 1386-component comparison. Thus pi Z(sp,v)=sum_{j>=0} s^(j+1) B_j. Choose the dual 330 cycle Y for p-flat wedge a and any U with Q0 U=tY; the existing product controls give existence.

## An exact one-cell reduction

On this straight non-null ray the literal ordinary Maxwell arrow on a is E(sp)a=eta s^2 a^#, where eta is its nonzero transverse normalization (eta=-1/2 in the archived three-form component convention at p^2=1). Use the chain identity before taking any Cartan trace. The Laurent reference cochain
    A(s)=eta^(-1) s^(-1) pi Phi_field(sp)a
is an exact formal Laurent preimage of pi Z(sp,v), with A_j=eta^(-1) X_(j+1) for j>=-1. This is only a comparison device; it is not admitted as a regular primitive. In particular its pole may not be removed without further proof.

The coefficient identities are Q0 A3=B2+t A2 and Q0 A4=B3+t A3. Q0 Y=0, Q0 U=tY, theta-degree parity |A3|=11 odd, and the regular-graph socle trace kills Q0 boundaries. Consequently
    Tr(B3 Y) = -Tr(t A3 Y) = Tr(A3 tY)
             = Tr((Q0 A3) U) = Tr((B2+t A2) U).
For any cubic-compatible regular w2, therefore, the requested scalar is exactly
    S4 = Tr(B3 Y - (B2+t w2)U)
       = Tr(t(A2-w2)U)
       = -Tr((A2-w2)tU).

This eliminates both explicit antifield coefficients Phi_3 and Phi_2 from the numerical read. It reduces the remaining missing literal datum to the single evaluated lower coefficient paired with the dual return:
    Tr((eta^(-1) pi Phi_(field,3)(p)a - w2(p,v)) (tU)).
Here the first factor is lambda^3 theta^9, tU is lambda^3 theta^7, and their product is lambda^6 theta^16 in the multiplicative graph reduction. The archive supplies the finite field circuit and existential cubic-compatible choices, but I found no materialized common cubic-compatible w2 in these evaluated coordinates, or exact U in those same coordinates. The expression is not numerically evaluated. One may use this shortcut without constructing any w3 or a full matrix.

## Exact affine dependence and limits

With the same p,a,Y,U and same lower compatible branch, the shift from a variation is
    Delta S4 = Tr(Delta w2 tU),
where Q0 Delta w1=0, Q0 Delta w2=t Delta w1, and t Delta w2 is Q0-exact (cubic compatibility). No independent variation of w3 contributes: tY is exact. Changing U by a closed cochain does not change S4, since t(A2-w2)=Q0(A3-w3) for a cubic-compatible w3. A Q0-exact change of w2 has no effect since Q0(tU)=0. If w1 is held fixed, the dependence pairs only the allowed closed Delta w2 classes with the secondary return [tU], not with [tY]. If tU is proved exact, variations with fixed w1 vanish, and more general variations transfer to the preceding degree by integration by parts. None of these identities establishes that the remaining literal pairing or the wider affine freedom is zero.

This is one non-null literal read in the factorized branch only, with no new rank job or release action.
