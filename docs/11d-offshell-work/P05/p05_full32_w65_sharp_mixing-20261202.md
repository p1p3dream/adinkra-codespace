# Sharp signed gravitino mixing for the constant W65 rest carrier

In the constant real Spin(10)-equivariant paired compression on \(S\otimes(54_+\oplus1_-\oplus10_-)\), the sharp negative squared norm per unit ordinary gamma-traceless gravitino is
\[
 0.604084<\nu_*<0.604085 .
\]
It is attained with shared sections and readouts. This improves the necessary metric-only bound \(1/2\); it is neither an optimum over other rosters nor a Lorentz or null result.

## The trace fixes the three-form branch norms

The only old scalar metric is in \(1_-\), and its entire charge image lies in the trace-spinor pair in degrees \(1/15\) there. The trace-spinor target can otherwise draw from \(1_-\) and \(10_-\), both negative. The scalar-to-trace arrow saturates the negative norm with the same paired projector, so the orthogonal residual vanishes. Thus the trace is locked in \(1_-\).

The old three-form has no \(10_-\) support. The literal embedded trace output \(E(Ja q)/60\) has summed negative norm magnitude \(4/5\) over 32 real charges for a unit ordered three-form. The scalar Fock trace map on degrees \(2/14\) has squared projection sum \(4I\), since each complex mode contributes twice its contraction or vacancy count. Its adjoint divided by four pins the actual map, including phase. The three-form pullbacks are consequently \(-1/5\) in \(1_-\) and \(7/10\) in \(54_+\), giving the old \(1/2\) in ordered form coordinates. All other positive three-form choices leave that trace map unchanged.

## Joint gamma-traceless equations

The reduced positive output frame has degrees \(1,5,9,13\) in one chirality. The reduced targets are \((\sqrt6,\sqrt{14})\) in fixed old source channel phases; the respective literal unit product projections have squared sizes \(1/3,1/7\) and both literal targets have square \(2\). Let \(z\) be the positive odd embedding. The negative part in \(10_-\) is invisible to the even-source columns and must have square \(\|z\|^2-1\).

For normalized metric modes \(a,b,c\) with \(c\) real and \(|a|^2+|b|^2+c^2=1\), and normalized form modes \(\alpha,\beta\), the archived squared outputs are
\[
\begin{array}{c|rrrr}
&1&5&9&13\\ \hline
|T_M|^2&|a|^2&(15/8)|b|^2&4c^2&(11/8)|b|^2\\
|T_A|^2&(7/3)|\alpha|^2&(14/3)|\beta|^2&5|\beta|^2&(10/3)|\alpha|^2 .
\end{array}
\]
Put \(x_j=|z_j|\). Cauchy gives the joint bounds
\[
\begin{aligned}
 |z^\dagger T_M|^2&\le x^TM x=x_1^2+(\sqrt{15/8}\,x_5+\sqrt{11/8}\,x_{13})^2+4x_9^2,\\
 |z^\dagger T_A|^2&\le x^TA x=(\sqrt{7/3}\,x_1+\sqrt{10/3}\,x_{13})^2+
                         (\sqrt{14/3}\,x_5+\sqrt5\,x_9)^2 .
\end{aligned}
\]

## Exact optimum and common phases

For \(\lambda(t)=\lambda_{\max}(tM+A)\) and any \(t>0\), every solution obeys \(\|z\|^2\ge (6t+14)/\lambda(t)\). The pencil is tridiagonal with strictly positive edges in order \(1,13,5,9\). Its top eigenvalue is simple, with positive unit eigenvector \(u(t)\). The derivative is \(\lambda'=u^TMu>0\), and \(\lambda''>0\) because this positive eigenvector cannot be an eigenvector of \(M\), whose isolated slots 1 and 9 have eigenvalues 1 and 4. Thus \(u^TAu/(u^TMu)=\lambda/\lambda'-t\) decreases strictly from \(3364/1035\) to \(5/4\). Let \(t_*\) be the unique root of \((6t_*+14)\lambda'(t_*)=6\lambda(t_*)\). Take \(x=\sqrt{6/(u(t_*)^TMu(t_*))}\,u(t_*)\); it saturates the two target squares exactly.

The metric row mode labels before their fixed phases are \(a,b,c,\bar b\). The corresponding form labels are \(\alpha,\beta,\bar\beta,\bar\alpha\). Denote the fixed phases by \(\mu_j,\eta_j\), respectively. Choose the phases \(\theta_j\) of \(z_j\) from
\[
 \theta_9=\mu_9,\quad
 \theta_5+\theta_9=\eta_5+\eta_9,\quad
 \theta_5+\theta_{13}=\mu_5+\mu_{13},\quad
 \theta_1+\theta_{13}=\eta_1+\eta_{13}.
\]
There is no phase cycle; the remaining four mode phases align both inner products with the fixed old phases. Choose the metric mode magnitudes proportional to \( (x_1,\sqrt{15/8}\,x_5+\sqrt{11/8}\,x_{13},2x_9)\) and the form magnitudes proportional to \( (\sqrt{7/3}\,x_1+\sqrt{10/3}\,x_{13},\sqrt{14/3}\,x_5+\sqrt5\,x_9)\). Normalize them. These attain both Cauchy bounds with the same \(z\). Use the real conjugate choices in the other chirality and any negative \(144\) vector of squared norm \(\|z\|^2-1\). Together with the fixed trace choices this gives isometric paired sections with the actual forward and signed-adjoint reverse channels.

The sharp value is \(\nu_*=(6t_*+14)/\lambda(t_*)-1\). The checker pins the archived coefficients, isolates \(4.38558495<t_*<4.38558497\) by characteristic derivative signs and rational top-eigenvalue intervals, and certifies the stated optimum bracket. It computes only a four-square pencil, not a carrier matrix.

Replay:

    out=$(mktemp)
    python3 scripts/offshell11/p05_full32_w65_sharp_mixing.py > "$out"
    cmp "$out" docs/11d-offshell-work/P05/p05_full32_w65_sharp_mixing-20261202.json

Receipt SHA-256: fbdf8fbdaf181ed1eb6974ad97676addc64597627889c0ea26830ae31ba3e7d9.
