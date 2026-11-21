# A literal null source head and the remaining first-order uncurled lift

20 November 2026. The higher-frame null route now has an explicit **literal** source head, not just independent target data or an equivariant existence argument. It has nonzero order-one Rarita curvature and satisfies both actual uncurled gravity laws at order zero. The entire intrinsic order-one response of that head has been compiled, and its uncurled defects have been reduced to exact potential targets. The remaining calculation is one coupled source-image solve.

## An exact source, with the primitive descendant bands absent

Use the reference null covector \(n=e^0+e^1\), momentum \(p=t n\), and \(t^2=0\). Take physical spinor basis column zero of the independently verified 128-dimensional null space. Its only two nonzero vector-spinor coordinates are \((2,30)\) and \((3,31)\) in the pinned basis. In the signed Clifford grading it lies in sector 16.

The reconstruction applies the actual transported metric columns and the full exterior-cubic part of the strict three-form plan, including the gamma-trace-determined time component of the frame. In sector 16 it processes 111 degree-28 complements, verifies the literal metric-null coefficients packet by packet, and reaches rank 165 on the **full transported spinor-three-form sector**, not only its gravitino projection. Exact rational reconstruction produces a 540-term \(H_{28}\). It has \(h_{29}=0\), and its transported \(D A_3\) is exactly the pure \(W^2\) image of the desired physical spinor, up to the documented overall normalization. In particular the two primitive descendant bands and the gamma-trace spinor band are absent. A separate 21-term \(H_{30}\) gives the entire required metric derivative on this direction, including longitudinal components. This enforces the first uncurled law at order zero without treating an order-zero longitudinal tensor as a \(t n\)-gradient. The top gravitino is exterior degree 32, so the reverse order-zero law holds as well.

## The literal order-one residual is now an exact data set

The compiler substitutes \(p=t n\) in the raw strict plan and carries out the normalized Clifford product, with \(d_a^2=t\) on the sixteen active charges. It includes both the one-contraction part of the cubic terms and the explicit momentum-linear \(pD\) terms. It then applies the fixed spinor projection with the two distinct Clifford normalization factors. A separate control substitutes the independent null target replay, performs its actual longitudinal repair, and obtains exactly zero residual under both compiled first-order quotient equations. This checks the field phases, connection, flux, and gradient conventions used in the intrinsic source calculation.

The source head by itself is **not** the first-order solution. With no linear source correction, its real projected metric and reverse residuals have 21,427 and 8,090 nonzero coefficients, respectively. The imaginary metric residual has 5,820, and the imaginary reverse residual is zero. These counts concern one chosen exact head, not an obstruction to any choice of head or correction.

Modulo the literal \(n\)-gradients at order one, an exterior-degree-\(k<32\) potential is uniquely determined by its exterior insertions. Inverting all 32 insertions and then reinserting every recovered coefficient gives these exact required **source correction** classes:

| Phase | \(h_{27}\) | \(h_{29}\) | \(v_{30}\) |
|---|---:|---:|---:|
| Real | 0 | 729 | 4,045 |
| Imaginary | 1,164 | 0 | 0 |

The entries are counts of nonzero rational coefficients, not ranks. The corrections, both phase-normalized raw readouts, and all quotient residuals are stored with exact rational values. The [reduction seal](../results/fk_eq40_20261031/physical-fk-frame28-literal-first-lift-20261120/first-uncurled-reduction-sealed.json) binds those bytes and the independent calibration.

## Why only one coupled source image remains

An independent metric correction at degree 29 is always attainable by \(H_{28}\) and the degree-29 scale. At zero momentum, the literal metric map is, up to its fixed nonzero normalization, the symmetrization of the Clifford derivative of a gamma-traceless frame. To check its tracefree cokernel, complexify to compact Hermitian gamma matrices and take the Hermitian adjoint in complementary exterior degree \(k\). For each second metric index, this adjoint is the operator
\[
 (K Y)_s=\sum_{a,d}(\Gamma_a)_{s d}\,w_dY_a
\]
on the degree-\(k\) coefficient; here \(w_d\) is exterior insertion. On a symmetric tracefree metric tensor the adjoint output is already gamma-traceless because the gamma anticommutator takes the metric trace, so the frame projector does not remove any of it.

The Hermitian block matrix \(P_{ab}=\Gamma_a\Gamma_b\) is positive and satisfies \(P^2=11P\). The spinor transpose of its blocks obeys
\[
 P_{ab}^{\mathsf T}=2\delta_{ab}I-C P_{ab}C^{-1}
\]
in the unitary compact charge pairing. Thus every slot action of the transposed block matrix is bounded above by \(2I\). Using \( \iota_i w_j=\delta_{ij}-w_j\iota_i\) gives \(K^*K\ge(32-2k)I\) on exterior degree \(k\). The exact compact replay verifies all 123,904 entries of the block identity. Degrees 29 and 27 correspond to \(k=3,5\), so the independent tracefree metric maps are surjective in both. Their trace coordinates are supplied by the corresponding independent scale. This is a finite-dimensional characteristic-zero result, and applies before taking the null gradient quotient.

Consequently the order-one \(H_{28}\) metric block can always supply the prescribed \(h_{29}\). Its added \(v_{32}\) can be compensated in the order-one forward law by the already surjective \(H_{30}\) and degree-31 scale metric map; it has zero exterior derivative in the reverse law. Lower exterior spinor corrections cannot alter the remaining block modulo gauge: the reverse equation has no lower inhomogeneous band, so such spinors have zero exterior insertions modulo the actual \(n\)-gradient and must already be gradients. Their metric response is itself an actual metric gradient.

The outstanding solve for this head is therefore exactly the **simultaneous** zero-momentum literal image of \(H_{26}\) and scale degree 27 in \((h_{27},v_{30})\), modulo the two actual null-direction gradient images. Independent surjectivity on metric coefficients does not prove the simultaneous lift. Conversely, failure for this chosen head would still require checking variations of the zeroth-order head in its actual leading kernel. Neither point claims that the off-shell physical \(F\), the independent \(K\), or irreducibility has been constructed.

[Source-head reconstruction](../scripts/fk/reconstruct_high_frame_source_head.py), [first-order literal compiler](../scripts/fk/compile_high_frame_first_momentum_head.py), [independent normalization calibration](../scripts/fk/calibrate_high_frame_uncurled_rows.py), and [exact correction targets](../scripts/fk/stage_high_frame_first_uncurled_correction.py).

The [literal first-order continuation](physical-fk-frame28-first-order-literal-survivor-20261120.md) closes the remaining simultaneous degree-27 metric and degree-30 gravitino source image. A metric-zero H26 source subspace fills all 1,080 required gravitino coordinates at both test primes and an independent determinant proves characteristic-zero surjectivity. The original typed frame and independent scale therefore admit a nonzero first-order null curvature satisfying both actual uncurled laws, on the rank-one square-zero jet. This is a higher-frame result, not a lift of the fixed 77 family or of the independent off-shell gauge arrow.
