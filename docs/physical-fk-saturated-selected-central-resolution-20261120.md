# A finite central resolution of the saturated physical equation quotient

20 November 2026. The actual saturated equation cokernel \(\bar C=(\operatorname{coker}E)/\mathcal T\) has a finite explicit **central** free resolution over the full polynomial momentum ring \(S=\mathbf Q(i)[p_0,\ldots,p_{10}]\). At the momentum vertex its projective dimension is exactly **10**, its depth is **1**, and all higher Betti numbers are known. It is not reflexive at that point. The statement does not replace right-PBW linearity by central linearity when drawing conclusions about an ordinary gauge arrow.

## Join the sector resolutions to the literal physical target

The [top exterior readout](physical-fk-frozen-null-top-volume-readout-20261119.md) identifies the selected shell module \(\mathcal T\), as a central module, with the direct sum of the independent ordinary Maxwell, Rarita and Einstein curvature modules on \(S/(q)\), \(q=p^2\). This is an exact polynomial module isomorphism, not just a match of the \(84,128,44\) fibre ranks.

For each ordinary sector, use the already published finite \(S\)-free complex with its factored differential:

* [Four-form complex](adynkra-11d-fourform-finite-seed-homotopy-20260912.md): the two exterior Koszul tails, meeting in the constant four-form generator. Its augmentation is precisely \(e\iota\).
* [Spinor two-form complex](adynkra-11d-fermion-finite-gauge-resolution-20260912.md): the gamma-trace projected first steps followed by the exterior contraction tail. Its augmentation is \(e\slashed p\,\iota\) on gamma-traceless two-forms, whereas the [literal ordinary generator](physical-fk-frozen-null-ordinary-generators-20261119.md) inserts \((2-WT)^{-1}\) after \(\iota\). Clifford trace and momentum contraction anticommute, so for gamma-traceless input \(T\iota=0\) and that insertion is exactly \(1/2\) on the receiving coefficient. This constant rescaling does not change any differential.
* [Weyl complex](adynkra-11d-weyl-finite-gauge-resolution-20260912.md): the Young-projected double-form contractions with the first trace projectors. The two contractions of the tracefree Weyl head have zero trace, so the trace reversal used in the literal ordinary generator has no effect. Both augmentations are the same double curl of that symmetric potential.

Write \(G_\bullet\) for the sum of those three finite free complexes, with differentials \(d_i:G_i\to G_{i-1}\). Augment it to \(\mathcal T\) by the inverse top exterior readout. This specifies the finite central resolution of the **actual** shell module. The [join replay](../results/fk_eq40_20261031/physical-fk-saturated-selected-central-resolution-20261120/exact.json) checks 19,360 Clifford trace-contraction columns and 199,650 double-form trace columns and authenticates the earlier sector certificates.

## Concrete chain map for the actual torsion inclusion

Use the actual equation presentation \(0\to P\xrightarrow E Q\to C\to0\). Its simple shell torsion embeds by
\[
j(z)=[E\widetilde z/q]\in C .
\]
For \(G_0\), select polynomial lifts of the augmented generators into \(P\). An unambiguous choice on each Weyl coefficient is the homogeneous harmonic representative of its class modulo \(q\), then extend the columns \(S\)-linearly. In characteristic zero, the decomposition into harmonic polynomials and multiples of \(q\) is direct, so this convention fixes a lift \(Z:G_0\to P\).

The two nonzero components of a chain map into \(P\xrightarrow E Q\) are
\[
\phi_0=EZ/q,\qquad \phi_1=Zd_1/q .
\]
The divisions are on **known divisible coefficient columns** and yield polynomial matrices. The first is divisible because each augmentation solves the physical equations on the shell. The second is divisible because \(d_1\) is an actual relation of that shell module, viewed inside \(P/qP\). They satisfy
\[
E\phi_1=\phi_0 d_1,\qquad \phi_1 d_2=0.
\]
The map is therefore correct in every degree with subsequent components zero. The residue argument for the [actual inclusion](physical-fk-selected-vertex-torsion-Betti-20261120.md#the-first-tor-map-is-also-zero) gives \(\phi_0(G_0)\subseteq\mathfrak m Q\) and \(\phi_1(G_1)\subseteq\mathfrak m P\).

The mapping cone gives the following factored resolution over \(S\), without inverting momentum:
\[
\begin{array}{c|c|l}
i&\text{free term}&\text{differential}\\\hline
0&Q&\text{quotient onto }\bar C\\
1&P\oplus G_0&(E,\ \phi_0)\\
2&G_1&(\phi_1,\ -d_1)\\
i\ge3&G_{i-1}&-d_{i-1}.
\end{array}
\]
The cone homology is the cokernel of the actual injective map \(j\) in degree zero and zero in every positive degree. These formulas are an exact operator construction using the verified section isomorphism and the sector matrices, not an export of the dense ambient PBW arrays.

## Minimal central ranks at the vertex

In the central residue fibre, the only nonzero constant part of a cone differential is \(E\bmod\mathfrak m\). Its kernel has dimension 4,026. Cancel its rank-many unit pairs in the vertex local ring; Gaussian block elimination gives an invertible block and the remaining Schur complement. All remaining differentials are zero modulo the central maximal ideal. In particular each higher central Betti number comes from the cone itself, not a possible alternating-sum cancellation.

| Homological degree | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| \(\beta_i^S(\bar C_{\mathfrak m})\) | 6,908 | 11,309 | 24,145 | 35,453 | 36,730 | 26,950 | 13,761 | 4,665 | 946 | 87 |

The degree-zero number is \(\operatorname{rank}_S Q-\operatorname{rank}_S P+4{,}026\) for the chosen equation row inventory, including its redundant rows. There are no terms above degree ten. The three sector Betti sequences are independently reproduced from the exact Cartan section dimensions; agreement with the published regularity seal authenticates the shifts. The last rank 87 is nonzero, so the Auslander-Buchsbaum formula over the 11-dimensional regular local ring gives depth one. The torsion-free quotient is thus not reflexive, despite being locally free everywhere off the vertex in the central category.

This finite resolution is **not** right-PBW-linear. The fact that it exists is compatible with the [infinite right-PBW projective dimension](physical-fk-selected-normal-exact-Betti-20261120.md) on the null quadric and does not construct the missing independent ordinary source \(K\).
