# Sharp origin exponents of the frozen descendant along momentum lines

19 November 2026. The momentum is varied symbolically as \(p=t n\), not evaluated at a nonzero point. Work over any module with the stated derivative action over \(\mathbf Q(i)[t]\), so \(t\) need not be invertible or injective. Assume literal curls \(G_4=p\wedge A_3\), \(R_\psi=p\wedge\psi\), and the unchanged full-superfield matter identity. This distinguishes on-shell Euler conditions from the extra origin-supported solutions.

## No division by the line parameter

Choose a *constant* vector splitting the nonzero covector \(n\) and use the transverse form coordinates. The actual ordinary curls have exact form \(G_4=n\wedge g\) and \(R_\psi=-2n\wedge v\), with \(g\) and \(v\) equal to \(t\) times the chart potential coordinates. Recover \(g,v\) by fixed contractions, not by division by \(t\). The frozen identity becomes
\[
 \nabla_a g=M_a v,\qquad \{\nabla_a,\nabla_b\}=i t B_{ab},
\]
where \(M\) and \(B\) are the constant projected matrices at direction \(n\). Set \(x_b=\nabla_b v/i\). The first constant-coefficient pivot identities normalize this system to \(x_b=t L_b g+N_b u\); they use only rational constants, and hold on any coefficient module. The anticommutator on \(v\) then gives the same second constant matrix as at \(n\), on the pair \((\nabla u,tv)\). Its exact ranks and target restrictions therefore apply to \(t v\), not automatically to \(v\).

## Nonnull directions

At the timelike reference direction the second matrix has full column rank. Thus \(t v=0\). Consequently each \(\nabla_a(tg)=0\), and the nonzero constant entry of \(B\) gives \(t^2g=0\). By Lorentz transport and rescaling of \(n\), the curvatures of ordinary potentials on every nonnull line satisfy
\[
 t R_\psi=0,\qquad t^2G_4=0 .
\]
These exponents are sharp: the exact origin jet over \(t^2=0\) has \(R_\psi\ne0\), and the jet over \(t^3=0\) has \(tG_4\ne0\). Therefore the line mass-shell equation holds without saturation, although the Euler equations need not hold before multiplication by \(t\).

## Null directions

At \(n=e^0+e^1\), the second exact projection says \(t v\) is in the 128-dimensional Rarita Euler space. Thus \(t E_\psi(R_\psi)=0\), where \(E_\psi\) is the ordinary triple-gamma contraction of the curl. For the other field, the replay applies every \(M_a\) to every one of these 128 vectors and verifies, on the resulting restored four-form, that \(\iota_{n^\sharp}(n\wedge M_a v)=0\). Since \(\nabla_a(tG_4)\) uses these same vectors, all \(\nabla_a\) annihilate \(t\iota_{n^\sharp}G_4\). The nonzero bracket gives \(t^2\iota_{n^\sharp}G_4=0\), or
\[
 t\, E_A(G_4)=0,\qquad E_A(G_4)=\iota_{p^\sharp}G_4 .
\]
Lorentz transport gives both statements on any nonzero null line. Neither factor of \(t\) can be dropped. The order-one nilpotent construction gives literal null-line curls with a nonzero Rarita defect. The order-two construction, using the exact null first lift, gives 36 spatial three-form coordinate choices with a nonzero Maxwell defect. It checks 14,745,600 theta-derivative coefficients.

The [receipt](../results/fk_eq40_20261031/physical-fk-unchanged-descendant-prolongation-20261119/sharp-polynomial-line-scheme-20261119.json) rechecks the complete first and second projected systems at both representative directions and all 4,096 Rarita-to-Maxwell checks. It does not identify the joint multivariate origin scheme: membership after restriction to every line need not imply membership in the full polynomial operator module. In particular the branch testing \(p^2G_4\) and \(p^2R_\psi\) over all eleven independent momenta remains separate.
