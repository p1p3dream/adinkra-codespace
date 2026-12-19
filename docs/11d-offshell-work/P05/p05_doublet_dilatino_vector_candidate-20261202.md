# P05: the dilatino and matter gaugino pass the pure-form forward test

A different published form-to-spinor projection passes the exact shared-map test on all 32 pure three-form input directions at pure time. The source action also preserves all 22 old form waves at zero tilt. Those are separate positive results. The published action does not complete the old system: its candidate extra spinors propagate.

## Source and fixed dictionary

Use the ungauged, flat-vacuum limit of [Nishino and Rajpoot's five-dimensional supergravity with one vector multiplet](https://arxiv.org/pdf/hep-th/0011066v2), Eqs. (2.4), (3.19), (3.20), (3.22), in orthonormal scalar and coset frames. The added rows are the published dilatino and matter gaugino variations. The former mixes a Maxwell curvature, a two-form curvature and a scalar gradient; the latter uses an independent Maxwell curvature and scalar gradient. These are not the previous tensor gauge rows with a metric correction. No metric variations or fitted coefficients enter.

For each Cartan copy choose \(u=5,9\), respectively selecting \(z_1=e_5+i e_6\) and \(\bar z_3=e_9-i e_{10}\). The ordinary source at \(p_7=0\) is
\[
 A^0_a=\sqrt{2}\,C_{a7u},\quad A^1_a=\sqrt{2}\,C_{a8u},\quad
 B_{ab}=C_{abu},\quad
 \sigma=\tfrac i2 C_{s_u},\quad \varphi=\sqrt{2}\,C_{78u},
 \qquad s_5=(5,9,10),\;\;s_9=(5,6,9).
\]
Indices on \(C\) in this dictionary are ordered. These are fixed weight polarization and normalization choices. In the flat vacuum the Chern-Simons part of the native three-form strength is quadratic and does not enter the rows.

With the indicated rescalings and \(\chi'=\sqrt{3}\chi\), the rows over \(\mathbf Q(i)\) are
\[
\begin{split}
 \delta\chi' &=
 \left(-\sum_{a<b}\gamma^{ab} F^0_{ab}
       +i\sum_{a<b<c}\gamma^{abc} G_{abc}
       -\tfrac32 i\sum_a\gamma^a S_a\right)\epsilon,\\
 \delta\lambda &=
 \left(-\sum_{a<b}\gamma^{ab} F^1_{ab}
       -i\sum_a\gamma^a P_a\right)\epsilon .
\end{split}
\]
Here \(F^0_{ab}=(p\wedge C)_{ab7u}\), \(F^1_{ab}=(p\wedge C)_{ab8u}\), \(G_{abc}=(p\wedge C)_{abcu}\), \(S_a=(i/2)(p\wedge C)_{a s_u}\) and \(P_a=(p\wedge C)_{a78u}\) omit the already absorbed vector and matter-scalar rescalings. This uses the complete ordered curvature coefficients, not just \(p_a C\) on the components touched by the sixth-axis gauge. The spinor convention is the pinned mostly-plus Clifford frame with upper volume \(+i\); all five external translation bilinears \(i C_{\mathrm{spin}}\gamma^a\) match the reference frame. The six-axis polynomial gauge test measures 210 curvature and 168 contracted row coefficient identities, all zero against the actual old gauge. Neither this pullback nor the translation check identifies the native five-dimensional algebra at nonzero tilt.

## Exact pure-form test

The curvature readout has rank 32 on the 32 ordinary pure-form inputs. Stack the eight old arrows horizontally as \(H\), and the two new spinor doublets on each Cartan copy as \(A\). The old image has rank 80, the standalone new rows rank 32, and the stacked image rank 96. Thus \(A|_{\ker H}\) has rank 16. The other 16 new output dimensions do not count as independent new directions relative to the old joint image.

For each parity of the graded Clifford simple, solve the simultaneous relations \(Y[H;A]_i=c_iX\) over \(\mathbf Q(i)\) before any return-arrow solve. The two exact solution spaces have dimensions 22 and 24. Evaluating a basis of each on the same pivot basis of the generated odd image and stacking the matrices gives rank **96/96 odd and 32/32 even**. In particular this is not an upper bound inferred from the number of simple maps: the evaluations separate the whole generated span and the whole input space. This supplies a finite one-sided embedding for the stated pure-form restriction. It requires neither the uncontracted curvature-spinor control nor a fit over arbitrary carriers.

## Native waves and why this is not a lift

The free terms of Eq. (3.19) give two massless Maxwell symbols, one two-form gauge symbol, two scalar symbols and two Dirac doublets per Cartan copy in the tested block. The graviton and gravitino of the native theory are not included in these channel counts, and the form block is not asserted to be a supersymmetric subtheory of that action. There is no quadratic multiplier imposing zero curvature. The checked rank sequence is:

| Fibre | Maxwell Euler / gauge | Two-form Euler / gauge | Scalar Euler | Dirac per four-component spinor |
| --- | --- | --- | ---: | ---: |
| Pure time \((1,0,0,0,0)\) | 4 / 1 | 6 / 4 | 1 | 4 |
| Null \((1,1,0,0,0)\) | 1 / 1 | 3 / 4 | 0 | 2 |

On this null fibre with \(p_7=0\), the checker restricts the **literal old Euler kernel modulo actual gauge** to pure form. Every one of its 22 independent waves satisfies the native readout equations, and the joint curvature/gradient readout has rank 22 on them. Each Cartan copy contributes \(3+3+3+1+1=11\) bosonic readout waves. This is not merely a comparison of dimensions: the old wave representatives map into the native kernels and are jointly separated.

The dilatino and gaugino have independent, nonzero Dirac kinetic terms, not algebraic auxiliary equations or fermion gauges. Each Cartan copy would add \(4+4=8\) odd null waves if those rows were realized by appending the native spinors with their own uncancelled kinetic. The two copies would add 16, with no corresponding new boson count from reusing old bosons. No identification of those null spinors with old waves, no auxiliary conversion and no completed Ward kinetic is shown. The result is a physically sourced **pure-form forward embedding and full zero-tilt form-wave readout**, not closure of the full 44-input section, a finite-tilt local lift, or reproduction of the full signed \(32|32\) spectrum.

[Checker](../../../scripts/offshell11/p05_doublet_dilatino_vector_candidate.py) and [exact receipt](p05_doublet_dilatino_vector_candidate-20261202.json). Receipt SHA-256: f6b92aca1caef45a2107ac95e94f35b7ae8f117c00213af14bdb3d1e6747dccd (byte-identical local replay).
