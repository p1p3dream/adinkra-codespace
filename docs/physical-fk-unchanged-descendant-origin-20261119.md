# Origin test for the unchanged four-form descendant

19 November 2026. This concerns the frozen matter identity
\[
 \nabla G_4=-\tfrac14 W^2 R_\psi,\qquad G_4=p\wedge A_3,\quad R_\psi=p\wedge\psi.
\]
The [nonnull and smooth-cone results](physical-fk-unchanged-descendant-nonnull-obstruction-20261119.md) use momentum charts. Neither their denominator-free coefficient checks *within a chart* nor their Euler identification prove a global statement at the origin.

## The unsaturated descendant does not imply the global Rarita equation

Work over \(\mathbf Q(i)[t]/(t^2)\) with \(p=t e^0\). This is an origin-supported first-order momentum jet, not a nonzero-null polarization. The pinned transported superspace derivatives have the realization
\[
 \nabla_a=\partial_{\theta_a}+\tfrac{i}{2}t\theta_a ,
\]
because the exact bracket at \(p=e^0\) is \(iI\). Take any constant transverse vector-spinor \(\psi\). Let \(A_3\) be the theta-linear potential obtained by taking the purely spatial coefficients of \(- W^2\psi/4\) as its theta coefficients. Then \(G_4=t e^0\wedge A_3\) and \(R_\psi=t e^0\wedge\psi\) are literal ordinary curls. The multiplication part of \(\nabla\) on \(G_4\) vanishes because \(t^2=0\). The theta derivative gives exactly \(-W^2R_\psi/4\), since \(W^2\) commutes with ordinary exterior multiplication. Both Bianchi identities hold.

For \(\psi=e^1\chi\) with any nonzero spinor \(\chi\), the component with upper index 2 of the Rarita Euler equation is a nonzero multiple of \(t\Gamma^2\Gamma^0\Gamma^1\chi\). The Clifford product is invertible and \(t\ne0\) in this ring. The exact replay covers all 320 coordinate choices of transverse \(\psi\) and 11,520 nonzero descendant entries, with zero residual. This rules out extending the smooth-cone **Euler** implication to the origin without saturation or extra equations, even with literal potentials. It does not contradict the smooth-cone theorem or the absence of a polynomial off-shell map from a free source. In this example \(p^2=0\); it does not decide whether \(p^2\) annihilates the full unsaturated descendant.

## A second-order origin jet violates Maxwell too

Work now over \(\mathbf Q(i)[t]/(t^3)\) with the same \(p=t e^0\). Let \(A_0\) be a constant spatial three-form. The exact first-prolongation lift in the timelike chart is \(x_b=L_b A_0\), with
\[
 M_aL_b A_0+M_bL_a A_0=\delta_{ab} A_0 .
\]
Take \(v=-\psi/2=i t\sum_b\theta_b L_b A_0\), and define
\[
 S_{ab}=M_aL_b A_0-\tfrac12 \delta_{ab}A_0,\qquad
 A=A_0+i t\sum_{a<b}\theta_a\theta_b S_{ab}.
\]
The displayed first lift makes \(S\) skew. Applying the left theta derivative to the quadratic part and adding the translation multiplication term gives \(\nabla_a A=M_a v\bmod t^2\). Multiplication by the ordinary outer \(t e^0\wedge\) then gives the full frozen descendant modulo \(t^3\), with literal ordinary curls. Nevertheless \(\iota_{p^\sharp}G=-t^2 A_0\ne0\), so this is not a Maxwell solution. An integer replay differentiates the theta terms explicitly for all 120 spatial form basis inputs and checks **14,745,600** coefficients. These two origin examples show that neither unsaturated Euler equation follows from the matter descendant globally.

## First full-curvature prolongation without a momentum chart

Set \(R=-R_\psi/2\), \(G=G_4\), and \(M=W^2/2\) in the form with one free spin index read as the derivative. In the unchanged identity \(\nabla_a G=M_aR\), define \(x_b=\nabla_bR/i\). The first prolongation has literal full-curvature equations
\[
 M_a x_b + M_b x_a = B_{ab}(p)G,\qquad
 \{\nabla_a,\nabla_b\}=i B_{ab}(p).
\]
Each of the eleven coefficient matrices of \(B\) was generated directly from the pinned ordered PBW multiplication. The independent arithmetic replay assembles \(M\) from the full Clifford wedge on two-forms. It treats the 3,630 formal entries \(p_v G_I\) independently and solves all **174,240** equations over the rationals. The exact rank on the 56,320 coordinates of \(x\) is **54,120**. The right-hand sides all lift; the remaining 2,200 \(x\) directions are free. No momentum component has been divided out, and the integer replay of the rational solution checks every original row. This prolongation alone does not force the Maxwell equation.

For the next prolongation \(p_v R\) remains an unconstrained formal coordinate before the exact coefficient solve. Five literal Spin rotations cover all 32 spinor grading sectors. Their action was checked on 56,320 translation cells, 316,800 entries of \(M\), and 1,760 gamma conjugation cells. This justifies transferring a full second-stage spinor sector to the others, not transferring a result from one sampled momentum. The second stage has 29,040 rows in one complete spinor sector, 2,200 differentiated free variables, and 605 formal \(p_v R\) coordinates. Exact rational elimination has full auxiliary rank 2,200 and leaves 165 rows on \(p_v R\); together with the ordinary curl Bianchi rows they have rank 220. Selection of original rows modulo a good prime followed by an exact rational solve gives the same ranks. The straight Dirac rows do not individually lie in this linear row space. The next polynomial calculation multiplies these rows by an independent momentum for \(p^2R\), and differentiates them once for \(p^2G\). The momentum-multiplied row span has rank 2090 on 2,420 generated rows; none of the 55 individual \(p^2R\) test rows is in it. Thus even multiplying the complete second-stage projected equations by momentum does not prove the global Rarita mass-shell identity. It does not prove that identity false in the full differential system. The completed differentiated test likewise does not derive any of the 330 individual \(p^2G\) rows from these particular equations. It checks all 32 grading blocks, not just a sample. [The full bounded receipt](../results/fk_eq40_20261031/physical-fk-unchanged-descendant-prolongation-20261119/global-polynomial-prolongation-quadratic-20261119.json) records the exact row-space exclusions for each sector. This still does not prove that either global mass-shell identity is false in the full differential system with the potential-level conditions retained.

## Reproduction

- Native fixture: `ADYNKRA_FK_DESCENDANT_GLOBAL_TRANSLATION=OUTPUT cargo test --bin adinkra-codespace frozen_unchanged_descendant_ -- --nocapture`.
- Origin jets: `python3 scripts/fk/verify_descendant_origin_first_order.py FIXTURE OUTPUT --timelike TIMELIKE_FIXTURE TIMELIKE_FIRST_MAPS`.
- Full polynomial prolongation: `python3 scripts/fk/solve_descendant_global_origin.py FIXTURE OUTPUT --jobs 5`. Optional exact FLINT acceleration uses `scripts/fk/exact_integer_rref_flint.c` compiled as a shared library, then passed with `--flint`. Use `--second` to run the larger next prolongation.
- [Exact witnesses and coefficient receipts](../results/fk_eq40_20261031/physical-fk-unchanged-descendant-prolongation-20261119/).

The [global vertex-support continuation](physical-fk-unchanged-descendant-vertex-support-20261119.md) identifies the complete additional second-prolongation row space as the gamma-traceless symmetric part of \(p\odot T R_\psi\), modulo exterior closure. Full device rank of the fourth momentum slice then proves \(\mathfrak m^2 p^2 R_\psi=0\) and \(\mathfrak m^3 p^2 G_4=0\) over arbitrary central coefficient modules. Literal-potential substitution alone does not prove the unmultiplied \(p^2 R_\psi\) identity from that row space. These bounds do not invalidate either unsaturated Euler counterexample above.
