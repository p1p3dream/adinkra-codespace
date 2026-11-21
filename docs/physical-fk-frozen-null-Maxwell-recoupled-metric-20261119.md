# A metric-free normalized Maxwell top witness and the full 71-input frame

19 November 2026. The normalized Maxwell top-curvature witness from the [upper-band calculation](physical-fk-frozen-null-Maxwell-covariant-upper-bands-20261119.md) has **zero entire ordinary metric curvature** on the exact polynomial shell. It needs no modification in the next lower source slots. All 53 new covariant inputs needed for the first lower matter test are now constructed. The degree-31 coupled matter equation still has to be applied to that source space.

## A single open covariant pair is sufficient

The four-form highest generator \(C=v_1^+\wedge v_2^+\wedge v_3^+\wedge v_4^+\) spans the top exterior power of an isotropic four-plane \(L\). Its line stabilizer is the parabolic preserving \(L\). On the null cone the open set \(\langle p^\sharp,L\rangle\ne0\) is one orbit of that parabolic. To see this use a Witt splitting \(L\oplus W\oplus L^*\) with \(\dim W=3\). The Levi action first carries the nonzero \(L^*\) coordinate of \(p^\sharp\) to a chosen coordinate. A unipotent with parameter \(A:L^*\to W\) cancels its \(W\) coordinate. The null equation then puts its \(L\) coordinate in the kernel of the surviving covector. A skew map \(L^*\to L\) can cancel any such coordinate.

For operators linear in \(C\) and already proved equivariant, the parabolic scaling of \(C\) cancels out of an equality test. Thus equality at one point of that open orbit proves the polynomial identity for this highest generator, and full Lorentz covariance extends it to the whole generator representation. This does not work for arbitrary noncovariant components or for a null point orthogonal to \(L\). The present calculation uses \(p^\sharp=v_4^-\), so the Cartesian lower momentum coordinates are \(p_7=1,\ p_8=i\).

## Factoring the large highest-weight problem

By the invariant pairing on the quadratic shell module \(R_2\), the degree-two polynomial source maps from \(\Lambda^4 V\) can be recoupled as maps from \(R_2\otimes\Lambda^4 V\) to the constant \(H_{27}\) and \(\Psi_{28}\) Weyl carriers. The external tensor product has four multiplicity-one types:

| Doubled highest weight | New frame maps | New scale maps |
|---|---:|---:|
| \((2,2,2,2,0)\) | 8 | 1 |
| \((4,2,2,0,0)\) | 13 | 0 |
| \((4,2,2,2,2)\) | 19 | 1 |
| \((6,2,2,2,0)\) | 11 | 0 |

The recoupling reduces the highest-weight source columns from **2,734,088** to **112,966**. The literal raising equations have exact rational kernels with these multiplicities. The 4090 independently verifies all four compressed frame ranks over \(\mathbb F_{257}\); the largest compressed matrix has 107,292 rows, 18,611 columns and rank 18,603. Its CUDA solve took 18.52 seconds in the concurrent run. On the donor side, 37 exact lowering words reconstruct \(C\otimes(v_4^-)^2\). The same words produce all 53 source maps at the open pair, with checked signed-integer bounds and no numerical reconstruction.

## All metric bands for the original witness

The exact grade-28 Riemann matrix has **5,186 nonzero rows and rank seven** across the 71 covariant inputs. The 4090 confirms rank seven on the same residues. Together with the degree-32 and degree-30 metric bands the rank is **nine**. The fixed normalized top Maxwell witness is already in this kernel: the exact correction in the 53 new inputs is empty. A separate contraction at \(p_5=1,\ p_6=i\) with a different Riemann chart also finds zero in every degree-28 entry.

The fixed witness is in \(pH_{29}\) alone, so \(DH\) generates only exterior degrees 30 and 28. There are no further metric bands for that witness. This proves zero **entire metric curvature**, not the metric selector for the combined selected physical output. In the finite 71-input truncation the three metric bands plus top normalization leave **61 affine parameters**.

## Literal matter row ready for source contraction

For the frozen matter source, \(\psi\) is the unchanged projection of \(\nabla A_3=C^{-1} D A_3\). The literal descendant residual is

\[
 p\wedge \Pi_{\rm prim}\,\nabla A_3,\qquad
 \Pi_{\rm prim}
 = I-\frac{W^2(15I-WT)T^2}{2160}.
\]

The denominator follows from the two eigenvalues 144 and 540 of \(T^2W^2\) on the spinor one-form. The staged bank kills the full \(W^2\) sector, passes 5,280 double-trace checks and agrees on all 5,280 input columns with independently curling \(\nabla A_3+W^2\psi/4\). At the open pair the bank has **1,267,200** nonzero Gaussian coefficients. The next computation feeds the degree-31 raw derivative coefficients from the wedge on \(A_{30}\) and the Clifford contraction on \(A_{32}\) into this bank. No descendant pass on the actual 71 source columns is claimed.

[Seal and replay operands](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-Maxwell-recoupled-metric-20261119/). The off-shell gauge lift and the decisive 77-column quotient remain separate.
