# Leading supersymmetry coaction normalization gate

Question: does the actual theta-derivative action on the constructed leading
gravitino source agree, up to pure-spinor-exact terms, with the component
supercharge action on the leading bosonic source? This must be tested jointly;
three separate field-shape normalizations do not settle relative signs.
The earlier printed field-phase contract remains unmodified and provisional.

Input W=S_parameter tensor V tensor S_gravitino, dimension 11264. Work at
p=0 in total internal degree six. The target is Gamma_3 tensor Exterior^3(S),
the gauge space Gamma_2 tensor Exterior^4(S), and preceding spaces are
S tensor Exterior^5(S), Exterior^6(S). Their equivariant multiplicities
must be measured before building a coefficient basis.

The bound minimal resolution has only the bosonic field homology at this
internal degree: Sym^2(V) plus Exterior^3(V). Independently count Hom from
W to this homology. There are four expected channels: graviton trace and
traceless pieces, plus two three-form channels. Do not assume that matching
only the familiar Gamma^2 three-form transformation excludes the other one.
The preceding gauge strand is exact, giving the predicted gauge image
rank gauge_dimension-previous_dimension+initial_dimension.

For any subsequent solve, construct complete equivariant target/gauge bases
and actual k action. Evaluate the actual theta derivative, not an assumed
field phase, and compare to the raw component BF coefficients with the
explicit qC=-S q convention. An extra cohomology component or a wrong relative
normalization must be retained as a failure, not absorbed silently into a
published-index convention. This is a leading generator-level coefficient
gate, not all-arity equivariance, an inverse map, or an irreducibility proof.

Initial inventory arithmetic is GPU exact integer enumeration and signed
Weyl sums, with an independent exterior-product dynamic program. The
histogram payload is compacted by a smaller fixed stride. Host work is
compilation, orchestration, IO and hashes.

## Smaller complete witness after the inventory

The exact counts are target ambient/ideal 207/96 (quotient 111), gauge
134/19 (quotient 115), preceding 43 and 6. The gauge image has dimension
78, and the closed target has dimension 78+4=82. Avoid constructing the
entire 207-dimensional ambient target as the first deliverable.

Instead, evaluate gauge images and four explicit bosonic cohomology maps
at the exact Gaussian-rational pure spinor e_0+i e_2. Split real and imaginary
parts into rational coefficient measurements. A rank-78 gauge-image minor
and rank-82 closed-space minor prove completeness by the inventory bounds.
This is valid only if those ranks are actually attained. No density or
open-orbit assumption is required: a nonzero rational measurement minor
itself proves injectivity on the finite-dimensional rational closed space.
All eleven pure-spinor quadrics must vanish exactly, not only modulo a prime.

Gauge graph pairing: (lambda lambda)(theta theta)(theta parameter)
(theta gravitino), plus one vector input. Use ranks 1/2/5, 0/3/4, 0..5,
0..11 respectively, all compatible contractions, and all twelve ordered
single/single/theta-pair partitions. Evaluate k using the two exact lambda
insertions and their exterior signs. The first rank family vanishes on
the pure-spinor seed and must not contribute a false image rank.

The four closed columns may be chosen as the full metric BF map and an
independent trace map, plus the standard three-form BF map and the distinct
Gamma^4 three-form map. Use the already proved leading bosonic source for
each output. Independence must be measured, not presumed from names.

For the subsequent derivative solve, the global leading identity permits
replacement of Phi_psi by (4/15)U_shape modulo k and the ideal. Since theta
differentiation anticommutes with k and preserves the ideal, its derivative
has the same cohomology class. This avoids re-expanding the raw inclusion.
An integer target is 16 partial_parameter U_shape, with expected coefficients
15 on the 4 Phi_h BF_h column and 60 on Phi_A BF_A, zero on the two extra
cohomology columns, if the stated qC convention is correct. Any discrepancy
is a real normalization/ordering diagnostic and must not be silently fixed.
