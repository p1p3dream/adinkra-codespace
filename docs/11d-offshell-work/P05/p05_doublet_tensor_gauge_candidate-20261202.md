# P05: independent three-form variation from a 5D tensor gauge multiplet

The specified tensor gauge coupling supplies genuinely new three-form-dependent fermion variations and preserves nonzero two-form curvature in the native action. It nevertheless fails the shared eight-charge embedding, before any coefficient fit. The obstruction also applies to additional rows confined to the same 14 ordinary source coordinates at pure time.

## Fixed source and gauge

The source is the [Kugo–Ohashi tensor gauge multiplet](https://arxiv.org/pdf/hep-th/0208082v3), not the vector–linear multiplier construction and not a map of old fermion outputs. Set the rigid background to unit central vector scalar with the other background components zero; set the auxiliary \(Z\sigma\) to zero only on the ordinary bosonic section. Equations (2.2), (4.14) and (4.15) give
\[
\delta\tau^i=-\tfrac14\gamma^{ab}(*_\mathrm{nat}dA)_{ab}\epsilon^i
              -\tfrac12\gamma^a\partial_a\sigma\,\epsilon^i.
\]
The pinned five-dimensional charge frame has the native gamma anticommutator and upper volume \(+1\), using [Fujita–Ohashi, Appendix A](https://arxiv.org/pdf/hep-th/0104130v2#page=22). Raising three Hodge indices with the opposite signature gives \(*_\mathrm{nat}=-*_\mathrm{old}\) at the same lower volume orientation.

The two copies of \((A_{\mu\nu},\sigma)\) are fixed to \((C_{\mu\nu 5},(i/2)C_{5,9,10})\) on the \(z_1=e_5+i e_6\) weight and \((C_{\mu\nu 9},(i/2)C_{5,6,9})\) on the \(\bar z_3=e_9-i e_{10}\) weight. These unit readouts pick \(z_1\wedge z_3\wedge\bar z_3\) and \(z_1\wedge\bar z_1\wedge\bar z_3\) for the scalars. No old charge arrow enters their construction. On the six-axis section the scalar projections are gauge-free, and the two-form gauge of the readout is \(A\mapsto A+p\wedge\Lambda\). All 168 quadratic charge-by-momentum coefficient checks against the actual old boson gauge are zero. This is gauge descent of the new arrows, not identification of the native gauged central generator with the old sixth translation.

## Pure-time test and exclusion

Use the literal \(44|80\) old gauge quotient at pure time. Concatenate the eight old boson-to-fermion arrows horizontally as \(H\), and concatenate the new rows as \(A\). On pure three-form inputs \(H_{\mathrm{form}}\) has rank 80; stacking \(A_{\mathrm{form}}\) raises it to 88. Thus \(A_{\mathrm{form}}|_{\ker H_{\mathrm{form}}}\) has exact rank 8. The tensor and scalar terms separately have restricted rank 8, not an additive count. With the zero-based charge/input column ordering of the checker,
\[
v=-e_{32}-i e_{64}+i e_{156}+e_{252}
\]
satisfies \(H_{\mathrm{form}}v=0\); detector row 0 gives \(1/2\) from the tensor term and 0 from the scalar term. In particular the tensor curvature contribution alone cannot be a shared postcomposition of the old form arrows.

| Shared eight-charge gate | Generated odd rank | Simple map dimension upper bounds | Maximum carrier rank |
| --- | ---: | ---: | ---: |
| Common silent input subspace, dimension 30 | 72 | 4, 0 | 32 |
| Whole augmented section | 96 | 6, 0 | 48 |

The generated ranks are exact over \(\mathbf Q(i)\). At both 1009 and 1013 reduction preserves these ranks, so the pivotal relation matrices reduce at the respective primes. An embedding into either parity of the graded simple must send all eight arrows through one common input map and one common output map. Imposing the horizontal-stack relations gives the indicated characteristic-zero upper bounds on the simple map dimensions. A basis of maps for either graded type supplies at most eight independent output rows per basis map. Arbitrarily many simple copies cannot repair either deficit.

At this fibre the 30-dimensional silent subspace is exactly the kernel of the two curvature and two scalar readouts (support rank 14). Thus any extra rows supported only on these same native source coordinates remain silent there. The 72 versus 32 contradiction excludes that support class for unchanged old arrows and gauge quotient, not just the displayed coefficients. It does not exclude enlarged support or changed old arrows, changed gauge, or an algebra with a genuinely different action of the central generator.

## Native curvature spectrum

In the native vector/tensor parent, the shifted large tensor in Eqs. (6.8), (6.14) has a nonpropagating mass block. Removing it leaves the ordinary tensor and scalar kinetics of Eqs. (6.5), (6.6), not a multiplier equation \(dA=0\). Use \(K_A=\iota_{p^\sharp}(p\wedge-)\), two-form gauge \(p\wedge\Lambda\), \(K_\sigma=p^2\), and the spinor Dirac symbol. For \(p_7=0\), their ranks at \((1,0,0,0,0)\) and \((1,1,0,0,0)\) are \((6,4,1,4)\) and \((3,4,0,2)\), respectively, with the last entry per four-component spinor. At the null fibre each complex copy has three two-form waves, one scalar wave and four spinor waves. Both explicit old waves \(e_2\wedge e_3\wedge u\), for \(u=z_1,\bar z_3\), satisfy the old Euler equations and have nonzero, coclosed native curvature. The internal scalar seeds also satisfy the old Euler equations and give unit native scalars.

This is the spectrum of the native source and retention of explicit old polarizations, not the full signed 32|32 spectrum of a combined model. Appending the two native spinors with their own kinetic would add eight odd null waves, not algebraic auxiliaries. The fixed attachment is excluded already by shared closure, independently of that spectral problem. A new candidate must reach outside this support on the ordinary section or change the old arrow/gauge assumptions; no metric retune is implied.

[Checker](../../../scripts/offshell11/p05_doublet_tensor_gauge_candidate.py) and [exact receipt](p05_doublet_tensor_gauge_candidate-20261202.json). The CPU replay matched byte for byte: SHA-256 `eebee67541b7faebb2dfb172ce7d27aa2c47728aabe0234f7568dffd5cb4a39d`.
