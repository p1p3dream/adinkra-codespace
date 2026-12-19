# P05: One exact PSD rank-two witness on both enlarged \(16\times16\) tensor restrictions

**The enlarged-square test passes.** A new shared swap-even \(H_{33}\) has exact rank two and inertia \((2,0,18)\). Each \(14\times14\) detector, each \(16\times14\) cross-augmented rectangle, and each full \(16\times16\) square including the two extra rows **and columns** has exact rank **9**. The square inertia is \((4,5,7)\) in both isotypes. This is a stronger test than the two earlier detector-only witnesses. It still does not settle either full \(36\times36\) tensor multiplicity block.

## Literal transfer on the extra rows and columns

The checker starts with rows \(14\ldots27,28,29\) of \((1,3)\) and \(12\ldots25,26,27\) of \((3,1)\), in the adapted nonscalar chart. Both square restrictions are independent of the high chiral blocks and of invisible \(H_{33}\) entries. From the full sealed transfer, the checker verifies three useful exact facts:

1. The added constant rows \(B_0\) and added square fit a rank-14 graph baseline, \(S_{\mathrm{aug},0}=L S_0 L^\dagger\), with \(L=[I;B_0 S_0^{-1}]\).
2. The full literal \(16\times16\) transfer has the *same* three congruence weights \(4,2,4\) as its principal detector. Its factors are \([K_a;E_a]\). This is checked on the entire Choi coefficient array, including the added square, not only the two cross rows.
3. The partner square follows by the actual output row swap (and its transpose on columns), with \(H_{33}\) transformed by \(\tau\) and the two outer Kraus channels exchanged while the middle is negated. The two extra rows are fixed by the output permutation. This is checked on the literal baselines and factors for both isotypes.

With the plus embedding \(T\), define \(Q\) by stacking \((B_0S_0^{-1}K_a-E_a)T\). The exact rank is six and the kernel has dimension six. If the plus-sector factor is \(NY\) with \(N=\ker Q\), the top and extra factor rows lie on the same fixed graph:
\[
 [K_a;E_a]\,TNY=L K_a TNY.
\]
This makes every cross column compatible with the detector kernel. It also gives the complete updated square \(L D L^\dagger\), not just a matching cross rectangle. Equivalently the cross multiplier after subtracting the baseline graph is zero; the multiplier in the original \(B(H)S_0^{-1}V=\ell z^\dagger\) equation need not be zero.

## A new certified root

The actual rank-six \(Q\) kernel forces the visible \(A,D\) slots to vanish in this ansatz. The resulting \(B,C\) factors split the Schur core into a \(4\times4\) part from the outer channels and a \(2\times2\) part from the middle channel. The cross terms between them vanish literally. Use \(J=I_2\) with a real-algebraic complex factor \(Y\), require the first core block to be zero, and require the second to be \(zz^\dagger\) with \(z\in\mathbb C^2\). This yields 20 real rational quadratics in 28 real coordinates.

The old roots were used only as starting information for a bounded solve in the new kernel chart; none of their frozen coordinates was retained. The new exact certificate fixes eight rational coordinates and contracts on the other 20 in a radius-\(10^{-8}\) rational box. The exact contraction bound is below \(0.003460\) and the center step bound is below \(1.225\cdot10^{-9}\). A nonzero \(Y\) minor and nonzero component of \(z\) are certified across the entire box. The verifier also compares all 20 center polynomials with a direct complex-matrix evaluation and checks the graph-compression identity there.

Thus \(H_{33}\) has rank two and the principal core is positive rank one. Exact Schur congruence gives the principal inertia \((4,5,5)\). The graph factor \(L\) then gives rectangular rank nine and square inertia \((4,5,7)\), on both sides. The box is a rational certificate for an isolated algebraic root, not a numerical-rank test. No global fit, full-block conclusion, or tilt is asserted.

[Exact verifier](../../../scripts/offshell11/p05_doublet_carrier_spin4_complement_extended16.py) · [Rational box](p05_doublet_carrier_spin4_complement_extended16_seed-20261202.json) · [Exact receipt](p05_doublet_carrier_spin4_complement_extended16-20261202.json).
