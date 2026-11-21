# Constructive basis for the leading gauge-parameter module

The verified ambient dimension is 22, with a 3-dimensional ideal subspace
and a 19-dimensional quotient. Construct actual Lorentz-equivariant tensors,
not just another character inventory.

Seeds are metric contractions of four Clifford bilinears and the free
vector index of psi:

 (lambda C Gamma_[r0] lambda)
 (theta C Gamma_[r1] theta)
 (theta C Gamma_[r2] theta)
 (theta C Gamma_[r3] psi_mu).

Take r0 in {1,2,5}, r1,r2 in {0,3,4} with r1<=r2, and r3 in 0..11.
Every seed has degree lambda^2 theta^5 and is covariant under Spin(1,10).
Higher Clifford ranks are allowed so epsilon-dual contractions are not
excluded merely by a low-rank presentation. No claim of seed completeness
is needed in advance: 22 independent seeds would meet the proven upper bound.

A graph records which antisymmetric-form slots are paired by the metric.
There are no self-contractions of an antisymmetric form. Group parallel
edges in increasing label order, then include their factorial multiplicity.
Keep canonical neighbor-slot order to determine the antisymmetry sign.
The covector input psi_mu contributes the required metric correction at
the distinguished vector vertex.

Evaluate exact integer polynomial coefficient functionals, reduced modulo
65521: one symmetric lambda pair, one increasing theta-five tuple, and one
vector-spinor input. Sampling is used only to prove tensor independence.
A nonzero 22-by-22 evaluation minor proves characteristic-zero independence
of these explicitly integral tensors. Together with the established
22-dimensional upper bound, this supplies a complete ambient basis.
It does not prove any new polynomial identity from favorable evaluations.

Order rank-1 lambda bilinears first. If three independent ideal tensors
are selected first, the remaining 19 selected tensors form a quotient
basis. Export graph definitions, sample coordinates, pivot rows/columns,
and an independently checked inverse of the selected finite-field minor.
Keep all coefficient and rank arithmetic on the GPU.
