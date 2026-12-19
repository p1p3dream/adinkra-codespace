# The quartic determinant in one unit-momentum frame

This implements the cubic elimination k*d-c*l algebraically and reduces all four coefficients to traces at the *same* unit p,a,v. No numerical scalar or freedom rank is inferred.

## The unit input also detects the cubic scalar

Fix the requested (p,p)=1, unit transverse three-form a, y=p-flat wedge a and v=y. Identify forms and vectors using the invariant metric. Let J(a)=sum_j e_j tensor (e^j wedge a) in V tensor Lambda^4 V, with dual bases. The contraction of J is (11-3)a=8a and the wedge is zero. Thus the traceless hook part of p tensor y is
    X = p tensor y - J(a)/8.
It is nonzero: invariant norm squared is 1-1/8=7/8, since J is adjoint to contraction. The wedge is also zero, so X is in the 3003. Symmetric polarization followed by wedging the other slot maps the actual cubic input p^2_sym tensor a to p tensor y. It kills the 7128 upon projection to 3003, and the 165 lands outside that projection. Hence at the unit input we can take Y3 in the dual cubic 3003 with label X. The pairing reads the same unique cubic coefficient as the previous null detector, up to a common nonzero factor. In particular a response known nonzero on the null probe is nonzero with this unit pairing too. Both c and k must be normalized with this same Y3.

## Four traces and one elimination

Use the actual normalized Laurent reference A(s)=eta^(-1) s^(-1) pi Phi_field(sp)a, where eta is the transverse Euler coefficient at this p. Write A2 for its s^2 coefficient. Pick one actual second-order solution w2_base with w1 held in the same factorized branch; it need not have been made cubic-compatible. Define
    L = w2_base(p,v) - A2,
    G = closed 330 adjusting direction evaluated on y,
    Q0 U = tY4,
where Y4 is the selected dual quartic 330. Then the four scalars at this input can be read as
    c = Tr(t L Y3),             k = Tr(t G Y3),
    d = Tr(L tU),               l = Tr(G tU).
Indeed Q0 A3=B2+t A2 gives R3_base modulo boundaries as tL, with B2=pi Phi_eq,2(p)a^#. The identity Q0 A4=B3+t A3 yields the quartic reference reduction in 83400658, including before choosing alpha in the detector expression. The formulas keep the sign from moving the odd t past the odd second correction. Both use the same normalizations, real or split unit frame, and multiplicative Cartan trace. They require only one field coefficient A2=eta^(-1) pi Phi_field,3(p)a and no antifield expansion.

The cubic equation is c+k alpha=0. The quartic trace after imposing it is (k*d-c*l)/k. A convenient genuinely compatible operand for the read is Lhat=k L-c G:
    k*d-c*l=Tr(Lhat tU).
Changing the arbitrary base by a multiple of G has no effect. Changing U by a closed cycle can alter the intermediate d or l before imposing cubic, but not the determinant: t Lhat is Q0-exact after cubic cancellation, so its trace against the changed cycle is zero. For any other allowed variation H of the lower solution, including an induced second correction from a change in w1, replace it by H-(c(H)/k)G before taking the quartic trace. Its contribution to the determinant is Tr((k H-c(H)G)tU). This is a separate functional on the remaining cubic-compatible directions, not a new freedom in alpha.

**First unevaluated operands.** The archive provides ranks for existence of a common second-order primitive and the nonzero cubic response, but not one materialized w2_base and A2 in the unit graph trace coordinates, nor a corresponding explicit U. The contraction above identifies the first missing numerical pair L with tU; it is not a zero test inferred from the already-known direct product vanishings. No full matrix or additional rank work.
