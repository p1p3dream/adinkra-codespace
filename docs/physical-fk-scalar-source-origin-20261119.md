# Exact scalar-source gauge quotient at the momentum origin

19 November 2026. This identifies the scalar-preserving source quotient of the fixed spinor semi-prepotential. It concerns the declared free \(G_2,G_5\) source laws and is not a construction of the independent ordinary two-form and gravitino target gauge arrows.

## Full polynomial source kernel

Let \(S=\mathbb Q(i)[p_0,\ldots,p_{10}]\), \(\mathfrak m=(p_0,\ldots,p_{10})\), \(k=S/\mathfrak m\), and \(\mathcal A\) be the ordered PBW algebra with \(\{D_a,D_b\}=2B_{ab}(p)\). In the pinned charge chart the scalar map is \(L(\Phi)=\sum_a D_a\Phi_a\). Give \(D\) weight one and \(p\) weight two. The shift on each source coordinate in the graded map \(L\) is one.

Write the eleven quadratic forms of the actual translation bracket as \(b_w(x)=\sum_{a,b} B^w_{ab}x_ax_b\). The 352 products \(x_a b_w(x)\) are independent over \(\mathbb Q(i)\). The exact matrix has 5,984 indexed cubic monomials and 2,592 nonzero rows. It splits into 160 blocks with one column and eight rows, and 32 blocks with six columns and 41 rows. The published left inverse was independently multiplied into the original coefficient rows. The literal charge-normalized \(G_1,G_2,G_5\) matrices form a basis of all 528 symmetric matrices, with \(G_1\) tracing onto the eleven momenta and the 517 \(G_2,G_5\) matrices spanning the trace-zero subspace \(W\).

This proves a quadratic presentation rather than assuming one. Start in the tensor algebra on the \(D_a\) and impose only \(W\). Choose the eleven symmetric degree-two expressions \(P_w\) using the normalized **literal** \(G_1\) basis, so \(D(x)^2=\sum_w b_w(x)P_w\) after imposing \(W\). The identity \([D(x),D(x)^2]=0\) now forces \([D_a,P_w]=0\) for all 352 pairs by the full cubic rank. The \(P_w\) commute with each other because they are quadratic in the \(D_a\). Thus the tensor quotient is precisely \(\mathcal A\) with \(P_w=p_w\). No extra commutation relations at higher orders are needed to present this algebra.

For completeness, a right-module syzygy of the row \((D_0,\ldots,D_{31})\) lifts to a tensor word sum in the two-sided ideal of \(W\). In a term \(u r v\) with \(r\in W\), a nonempty \(u\) leaves \(r\) in the suffix after splitting off the first letter, and that suffix vanishes in \(\mathcal A\). The terms with \(u\) empty are precisely right multiples of the \(G_2,G_5\) gauge columns. Therefore
\[
\ker L=\operatorname{im}(G_2,G_5)
\]
over the **full** polynomial ring, not just on the nonzero momentum charts. The 517 generators are minimal in weight two, and their weight-three relations have dimension 5,632. This last count does not describe all higher gauge-for-gauge generators.

The [coefficient certificate](../results/fk_eq40_20261031/physical-fk-scalar-source-origin-20261119/sealed.json) gives all 55 identities expressing \(p_bG_1(u_a)-p_aG_1(u_b)\) in the **literal** \(G_2,G_5\) basis, normalizing \(L G_1(u_a)=p_a\). The 42,186 recorded right-multiplier cells were replayed using an independent word-normalization order. A changed multiplier was rejected. The claim is not merely that the transverse vector generators have zero scalar variation. They are redundant in the already specified polynomial source gauge image.

## Augmentation ideal and the exact specialization defect

The image of \(L\) is the augmentation ideal \(J\subset\mathcal A\). Every nonempty ordered \(D\)-word is in the image. The eleven \(p_w\) are in the image by the normalized \(G_1\) expressions; the constant coefficient modulo \(\mathfrak m\) is the only missing scalar. Hence
\[
\mathcal A^{32}/\operatorname{im}(G_2,G_5)\ \simeq\
J=\mathfrak m\oplus\!\!\bigoplus_{\varnothing\ne I\subseteq\{0,\ldots,31\}} S D_I
\]
as central modules, with the weight-one shift on the first module understood. In particular there is no origin-supported torsion in the polynomial source quotient. Its Hilbert series is \((1+t)^{32}/(1-t^2)^{11}-1\). Its only nonfree central summand is \(\mathfrak m\); the higher minimal central Betti numbers are the truncated momentum Koszul resolution, \(\binom{11}{i+1}\) in weight \(2(i+1)\) for \(1\leq i\leq10\).

Now specialize the already fixed form map to \(T=S/I\) for \(I\subseteq\mathfrak m\). Right exactness identifies its source quotient with \(J\otimes_S T\). Tensoring \(0\to J\to\mathcal A\to k\to0\) gives the **exact** defect
\[
\frac{\ker L_T}{\operatorname{im}(G_{2,T},G_{5,T})}
=\operatorname{Tor}_1^S(k,T)= I/\mathfrak m I .
\]
Thus the isolated vertex has 11 extra classes, the full null quadric \(I=(p^2)\) has one extra class of weight four, and the thickening \(I=\mathfrak m^n\) has \(\binom{n+10}{10}\) extra classes in weight \(2n\). They are killed by \(\mathfrak m\). In the null case the extra class is represented by the normalized vector shift with coefficients \(\tfrac12\partial_{p_a}(p^2)\), not by a specialized polynomial Koszul generator.

This is a base-change distinction. If scalar-preserving **vector** gauges are recomputed in \(T\), rather than specialized from \(S\), those extra classes are all gauged away. For \(f\in I\), write \(f=\sum_a p_af_a\). The normalized \(G_1\) shift \(\sum_aG_1(u_a)f_a\) represents the class of \(f\) in the defect and preserves the scalar modulo \(I\). This proves surjectivity onto the entire defect, including nonreduced origin jets. It does not declare these extra vector shifts physical target gauge laws.

## Independent device checks and the 77-column consequence

The [device receipt](../results/fk_eq40_20261031/physical-fk-scalar-source-origin-20261119/verified.json) binds 96 independent exact Gaussian-residue blocks modulo 257, using the actual \(G_2,G_5\) matrices and PBW multiplication:

| Base and weight | Literal source dimension | Gauge rank | Scalar image | Defect |
|---|---:|---:|---:|---:|
| Vertex, weight 2 | 1,024 | 517 | 496 | 11 |
| Vertex, weight 3 | 15,872 | 10,912 | 4,960 | 0 |
| First thickening \(S/\mathfrak m^2\), weight 4 | 169,984 | 128,502 | 41,416 | 66 |

The calculation at the origin is not a numerical rank extrapolation. The full-order identities and the Tor calculation above give the characteristic-zero proof. The device checks independently exercise the actual form map in the affected low weights.

For the sole corrected 77-column descent line, the [already established polynomial factorization](physical-fk-77-geometric-vector-descent-20261119.md#the-gauge-lift-and-quotient) is \(\widetilde A_*=M L+K_{\mathrm{vec}}B\). It survives every central base change as an operator identity. Every extra class in the displayed defect has zero \(L_T\), and its image is therefore in the actual vector gauge image of the specialized geometric target. It cannot yield physical curvature through this line. This excludes a possible **scalar-invisible** origin escape. It does not classify scalar-visible origin-supported solutions of the unsaturated descendant or construct the missing frozen physical \(F,K\).

## Reproduction

Export the actual normalized symmetric matrices with the native test `physical_x5_source_gauges_preserving_scalar_semiprepotential_are_two_and_five` and `ADYNKRA_FK_EXACT_SCALAR_SYMMETRIC_GAUGES`. The algebraic construction is `scripts/fk/certify_scalar_source_origin.py` and the independent checker is `scripts/fk/verify_scalar_source_origin.py`. The GPU input recipe is `scripts/fk/stage_scalar_source_origin_rank.py` with the existing exact sparse CUDA eliminator.
