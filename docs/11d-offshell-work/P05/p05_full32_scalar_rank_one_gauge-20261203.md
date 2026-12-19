# Rank-one scalar Ward form does not evade the stationary sign obstruction

On the real rational timelike line, a rank-one Ward form on the same two \(120\) multiplicity copies, with its entire generic radical realized by actual gauge, leaves a **single real \(120\)** as the generic joint multiplicity. Its induced kinetic is one common scalar times the definite reference under the formal opposite-time pullback. It cannot retain the authenticated mixed-sign stationary old kinetic. This does not require checking any null wave, fitting new arrows, or identifying the two opposite radicals by hand.

## Rational joint descent

Take \(F=\mathbb R(t)\) on \(p=t e_0\) and use \(t\mapsto -t\) as the formal involution. The full odd charges square to \(t\) on the generic quotient. The real signed-permutation reference with \(B_a\) constant and \(F_a\) multiplied by \(t\) realizes the split algebra
\[
 \mathrm{Cl}_{32}(F,t)=\operatorname{Mat}_{65536}(F)
\]
by the trace-orthogonal PBW word test. No square root of \(t\) is needed in the reference. Its compact lift commutes with parity, so its Spin(10) action is constant in the valise. The right \(120=\Lambda^3\mathbb R^{10}\) is absolutely irreducible. Over an algebraic closure the full scalar isotype is \(S\otimes120\) with multiplicity two, in the same grade orientation. The Hom space of joint, parity-preserving rational intertwiners from \(S\otimes120\) has dimension two by base change of its linear equations. Evaluation of that Hom space is an isomorphism after extension, hence over \(F\). This is the rational simultaneous frame, not an endpoint interpolation or a claim of regularity at \(t=0\).

In that reference choose \(K_*(t)=t^2G_B\mid tG_F\) on \(S\otimes120\), with \(G_B,G_F\) positive definite. For the actual covariant kinetic use the formal change \(U(-t)^T K(t)U(t)\). Comparing the two Ward identities makes its ratio to \(K_*\) commute with the Clifford algebra and the compact group. Hence the ratio is a rational matrix \(B(t)\) acting only on the two multiplicity labels. Formal paired symmetry gives
\[
 B(-t)^T=B(t).
\]
In particular this does not force \(B(t)^T=B(t)\) at fixed \(t\). The rank-one test includes the real skew component of the previously audited two-copy family.

## Generic gauge quotient

Suppose \(B\) has rank one and is not zero. Its left radical at \(t\) is the right radical at \(-t\). At least one diagonal entry is nonzero in \(F\): if both vanish, formal symmetry makes the two off-diagonal entries either both zero or both nonzero, so the rank is zero or two. After a constant permutation take \(B_{11}\ne0\), and let \(v=(1,0)^T\), \(g(t)=(-B_{12}/B_{11},1)^T\), \(X(t)=[\,v,g(t)\,]\). The rational identity is
\[
 X(-t)^T B(t)X(t)=\begin{pmatrix}h(t)&0\\0&0\end{pmatrix},
 \qquad h(t)=B_{11}(t)=h(-t)\ne0.
\]
The two kernels appear in their actual opposite slots, so no same-time self-adjoint assumption was made. The checker includes an asymmetric rank-one matrix with distinct left and right radicals to test this sign convention.

If the actual gauge image equals the radical over \(F\), quotienting leaves \(S\otimes120\), with \(3{,}932{,}160\) coordinates per parity and kinetic \(h(t)K_*(t)\). This is a statement on the rational timelike line. A particular local gauge image may fail to be saturated, even if it has that same generic image. Extra torsion at \(t=0\) then changes the local quotient and its specialization but not the rational quotient. For instance \(t g(t)\) is generically the same line but leaves a \(t\)-torsion class in the regular quotient. Torsion pairs to zero into the free coefficient ring and is not a second nondegenerate stationary component.

## Contradiction with the retained old action

Let \(\Phi(t)\) be the stationary lift of the actual retained old coordinates, composed with the rational reference change and projection onto the surviving multiplicity. The proof applies if the lift is rational or Laurent and allows poles. Even a generically singular auxiliary block is covered if stationarity is consistent for all old inputs. The effective kinetic is its formal pullback since the auxiliary Euler row vanishes. In each parity, after dividing by the indicated time weight \(t^\nu\),
\[
 \widehat K(t)/t^\nu =h(t)\Phi(-t)^T G_\pi\Phi(t),
 \qquad \nu=2\text{ even},\ \nu=1\text{ odd}.
\]
For \(\Phi(t)=t^m L+\cdots\) and \(h(t)=t^\ell h_0+\cdots\) with \(L\ne0\), the leading coefficient is precisely \(h_0(-1)^m L^T G_\pi L\). The definite \(G_\pi\) makes it nonzero and semidefinite up to a common sign; arbitrary poles do not permit cancellation of this leading coefficient. Neither old leading form is semidefinite: their authenticated inertias are \((174,1)\) and \((288,32)\). Thus the rank-one form cannot give the unchanged effective stationary action.

The kinetic factorization also excludes that stationary action if only part of the generic radical is actual gauge: that case is not a one-\(120\) **field** quotient, but its kinetic still factors through the same one-\(120\) nondegenerate block. This does not justify calling any leftover radical directions gauge. A changed presentation with a different joint multiplicity, a different action, or only an on-shell comparison is not covered. No null claim is made about the genuine gauge ranks or spectrum of such a presentation.

Replay with NumPy and SymPy:

    out=$(mktemp)
    python3 scripts/offshell11/p05_full32_scalar_rank_one_gauge.py > "$out"
    cmp "$out" docs/11d-offshell-work/P05/p05_full32_scalar_rank_one_gauge-20261203.json

Receipt SHA-256: eb31e5fb46382434548f6e75f727eb37fdf15360ec0601d1683c4c547a1b5a98.
