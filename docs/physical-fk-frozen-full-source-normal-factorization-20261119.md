# A finite normal filtration for the full frozen ordinary source map

19 November 2026. The strict matter projection can increase each sorted normal Smith exponent of the full frozen ordinary source by at most one. The remaining exponents are governed by the earlier map into the metric gauge quotient and the literal three-form. This gives an explicit bound of **11** for every finite normal exponent of the original ordinary curvature map, and an exact reduction of the remaining multiplicity calculation.

## Separate the source extraction from the strict target projection

Use a smooth nonzero null chart with \(p(n)=1\) and work over the normal discrete valuation ring \(\mathcal O\), with parameter \(q=p^2\) and fraction field \(K\). The ordinary Riemann map identifies the metric quotient \(\overline h\) with a split submodule of the ambient curvature space: its inverse on the image is contraction against \(n\) in both exterior pairs. This changes no local Smith factors. The unchanged strict source curvature map can therefore be factored as
\[
M \ \xrightarrow{\ \Phi=(\overline h,A_3)\ }\ 
B \ \xrightarrow{\ U=I_{\overline h}\oplus L\ }\ C,
\qquad F=U\Phi ,
\]
where \(L(A_3)=(p\wedge A_3,p\wedge\psi(A_3))\). The [strict matter theorem](physical-fk-frozen-strict-normal-elementary-divisors-20261119.md) proves \(U\) injective over \(K\), and its only positive elementary divisor is \(q\).

Put \(P=\operatorname{im}\Phi\) and \(N=(KP)\cap B\), the saturated precursor lattice. The lattice describing saturation of the full curvature image pulls back to
\[
N^+=\{x\in KP:Ux\in C\},\qquad
N\subseteq N^+\subseteq q^{-1}N .
\]
The precursor torsion is \(N/P\), and the full curvature torsion is \(N^+/P\). The enlargement is determined by the residue subspace
\[
W=qN^+/qN
  =(N/qN)\cap\bigl(0_{\overline h}\oplus\ker L_q\bigr)
  \quad\text{inside }B/qB.
\]
Here \(N/qN\to B/qB\) is injective by saturation. Thus \(W\) is the overlap with the strict null-flat matter potentials **after precursor saturation**, not automatically the overlap of the raw null source image.

For \(j\ge0\), let \(S_j\subseteq N/qN\) be the reduction of \(q^{-j}P\cap N\), and \(S_{-1}=0\). Its dimension counts precursor exponents at most \(j\). Put \(w_j=\dim(W\cap S_j)\), with \(w_{-1}=0\). Then the number of full curvature exponents at most \(j\) is exactly
\[
c_F(j)=\dim S_j-w_j+w_{j-1}.
\]
Indeed, the reduction of \(q^{-j}P\cap N^+\) in \(N^+/qN^+\) first projects to \(N^+/N\), where its image is \(W\cap S_{j-1}\). In the kernel of that projection the image is \(S_j\) modulo \(S_j\cap W\). Hence the matter projection moves exactly \(w_j-w_{j-1}\) precursor exponents \(j\) to \(j+1\). The [verification receipt](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-full-source-normal-factorization.json) checks this formula in 72 independent small DVR controls using determinantal divisors, and binds the exact rank of the physical precursor data. The formula itself follows from the lattice argument.

In particular, no more than 757,202,944 columns can receive a matter-induced increment, the complete strict null matter kernel dimension. The actual grade-31 frozen source reaches every top transverse flat matter potential at zero metric curvature: 9,216 directions on one active column, or **2,359,296** on the full regular PBW carrier. These lie in \(W\cap S_0\). They contribute exponent-one factors for the full map regardless of how the remaining precursor exponents are distributed.

## A finite bound for the source part

Write \(p(q)=p_*+q n_*/2\) and \(q=\tau^4\). As in the [normal transport argument](physical-fk-frozen-strict-normal-thickening-bound-20261119.md), reach \(p(q)\) from the nonnull reference by boost and a momentum dilation \(\tau^2\). The combined forward PBW coefficient transport has pole at most \(\tau^{-32}\), and its inverse has no coefficient pole.

Rescale the old frame relative to the scale by \(\tau^{-1}\) on the input side. This is forced by the homogeneous degrees of the literal extraction: the frame metric has one derivative and the scale metric has none; the frame \(A_3\) has \(D^3\) and \(pD\) terms and the scale \(A_3\) has \(D^2\). With this choice, the transported quotient metric has no additional dilation factor, and the transported \(A_3\) has the common factor \(\tau^2\).

| Factor in the transported generalized inverse of \(\Phi\) | Maximum pole in \(\tau\) |
|---|---:|
| Forward frame: PBW, vector-spinor boost and relative rescaling | \(32+2+1+1=36\) |
| Forward independent scale | \(32\) |
| Inverse quotient metric | \(4\) |
| Inverse three-form and its explicit dilation | \(2+2=4\) |

For the quotient metric, use transverse directions and \(n_*\) as fixed representatives of the vector quotient by \(p(q)\). The inverse boost on a pair of \(n_*\) slots has pole \(\tau^{-4}\); there is no Riemann momentum factor in this quotient. The three-form exterior inverse can contain at most one pole vector.

At the nonnull reference choose a coefficient-linear generalized inverse \(G_*\) on the actual image of \(\Phi_*\), so \(\Phi_*G_*\Phi_*=\Phi_*\). Transport it by these matrices. The pole is at most \(\tau^{-40}\); averaging over \(\tau\mapsto i^j\tau\) descends it to a chart generalized inverse with pole at most \(q^{-10}\). The remaining chart transforms only involve units. In Smith coordinates the diagonal entries of any generalized inverse on nonzero diagonal slots are the inverse powers of \(q\), so every precursor exponent is at most **10**. The one-step lattice enlargement proves that every finite full-source exponent is at most **11**. None of this assumes that the reference map is onto the ambient metric and matter target.

The exact precursor filtration remains to be computed. It suffices to determine \(S_j\) and its overlap with \(W\) through order 10; the strict matter projection requires no further high-order search. This is for the 924,225,306,624-rank ordinary curvature map of the original typed source, not the axis-retained cubic diagnostic. It neither counts all full-source Smith multiplicities nor supplies the missing frozen off-shell gauge equivalence.

The [weighted constant rank-profile continuation](physical-fk-frozen-source-weighted-normal-rank-20261119.md) reduces the full normal calculation to two finite weight grids of a single normalized nonnull matrix and improves the full-source bound from 11 to 10.
