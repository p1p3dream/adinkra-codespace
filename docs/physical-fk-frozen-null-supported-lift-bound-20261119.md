# The global frozen null lifting defect is killed by the fifteenth momentum power

19 November 2026. On the **full exact mass shell**, the same frozen, selected physical curvature image now obeys
\[
\mathfrak m^{15}\mathcal T \subseteq F_{\rm ord}(C)\subseteq \mathcal T .
\]
Here \(C\) is the original source constrained by the ordinary Euler equations, unchanged matter descendant and metric selector, with no hook-zero equation added. This improves the previous eighteenth-power bound. The result does not assert that the vertex defect is nonzero or that fifteen is optimal.

## Use the support of the actual physical lift

At the reference null momentum the complete regular physical quotient is a simple right active Clifford module of dimension 256. Its normalized source lift uses **radical exterior degrees 15 and 16 only**: the matter input is at degree 15, and the metric input at degree 16. The scale leg is zero. Right multiplication by active words changes only the active factors and leaves these radical degrees unchanged. Thus a coefficient-linear reference section exists with image in the span of those two degrees. Its input can still be taken to be just the four-form curvature, because that projection is injective on the simple selected quotient. Averaging the extension over the Spin centre preserves the support of its image.

In the notation \(a=p\cdot n_*\), \(b=p\cdot p_*\), \(t^2=a\), and \(v\) nine-dimensional transverse, the exact null relation is \(v^2=-2ab\). Use the combined spin transport from the [previous bound](physical-fk-frozen-null-refined-lift-bound-20261119.md):
\[
g_\Sigma=t\Pi_++t^{-1}(\Pi_-+H(v)).
\]
The reference radical is precisely the plus space; the active space is the minus space. The pinned charge bracket and spin pairing verify this identification directly. The shear part \(H(v)\) maps radical columns into the active space and vanishes on the active space.

## The large shear minors contain explicit powers of the transverse square

Identify the two 16-dimensional spaces by the invertible Clifford map induced by \(n_*\). Up to a nonzero constant, \(H(v)\) from radical to active is then the 16-by-16 transverse Clifford pencil \(Z(v)\), with
\[
Z(v)^2=v^2 I.
\]
The nondegenerate nine-variable quadratic \(v^2\) is irreducible. Over the DVR at \((v^2)\), the displayed inverse gives Smith exponents at most one, and \(\det Z(v)^2=(v^2)^{16}\) gives torsion length eight. Hence the pencil has eight unit and eight simple factors there. Every \(s\)-by-\(s\) minor of \(H(v)\) is therefore divisible by \((v^2)^{\max(0,s-8)}\) as a polynomial. On the exact mass shell these factors supply \(a^{\max(0,s-8)}\) and cancel part of the apparent chart pole.

For a reference PBW exterior term with \(r\) radical factors and \(j\) active factors, suppose \(s\) radical columns use the shear. Those columns have alternating coefficients given by the \(s\)-by-\(s\) minors. There are only sixteen active directions, so \(s\le\min(r,16-j)\). After cancellation the power in \(t\) is at least
\[
 r-j-2s+2\max(0,s-8)=r-j-2\min(s,8).
\]
Taking the minimum over all \(j\) and \(s\) gives **\(-9\)** for \(r=15\) and **\(-8\)** for \(r=16\). This bound allows all sixteen active exterior degrees, not just those occupied in one representative. The external frame contributes at worst another \(t^{-3}\), so the forward source section now has pole at most \(t^{-12}\). The previous \(t^{-18}\) bound for the inverse ambient four-form input is enough. Their product has pole at most \(t^{-30}=a^{-15}\). The Spin-centre averaging descends the section to the ordinary chart coordinate \(a\).

## From chart denominators to the full null cone

Multiplication by \(a^{15}\) yields a polynomial source lift of \(a^{15}y\) for every \(y\in\mathcal T\), since the chart equations continue as polynomial identities in the exact null domain. By covariance the same assertion holds for every null chart form \(p\cdot n\). Their fifteenth powers span the full degree-15 null coordinate ring by the apolar harmonic argument from the previous bound. Thus they generate \(\mathfrak m^{15}\), giving the stated inclusion on the full exact mass shell.

The [exact replay](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-supported-lift-bound.json) binds the actual two-degree source lift and checks the charge convention, all 81 transverse Clifford pair identities, the independent rank-eight transverse null specialization, both chart transports, and the finite pole minimization. No GPU rank of a new vertex matrix or lower-degree global lift is claimed. The frozen independent off-shell gauge arrows remain absent in the unchanged strict construction.

The [high active four-form readout](physical-fk-frozen-null-high-active-lift-bound-20261119.md) keeps this forward bound but improves the inverse estimate. It supersedes the annihilating exponent with **8** for the original selected physical image.
