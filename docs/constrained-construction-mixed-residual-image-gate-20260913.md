# Spin(10) image multiplicities of the mixed residual tensors

September 13, 2026. Continue the frozen793 seed and its exact all-charge
residuals. No coefficient refit or source embedding is introduced.

At timelike momentum p=(1,0,...,0), the compact stabilizer is Spin(10).
Under its spatial rotation action the seed X decomposes as

3*1 + 4*10 + 4*45 + 3*120 + 210.

These are exterior forms of spatial degrees0,1,2,3,4, respectively.
For each degree, copies come from purely spatial forms of that degree
and time-wedged forms of the next degree. Degree4 has just one copy.
None of these spatial exterior powers is reducible for Spin(10).

For XB, form the positive image Gram over ALL ordered charge pairs and
all175 old-boson input coordinates. The charge-pair metric is the tensor
square of the Euclidean spinor metric. Its invariance is joined to the
actual pinned matrices by checking all45 spatial gamma-bivector generators
are skew-transpose, on all1024 matrix entries each. This is not an
assumption that arbitrary spinor conventions have Euclidean metric.

The old-boson input metric is the symmetric-tensor/Fock form metric,
not the identity on triangular metric-component labels. Its inverse,
after clearing a factor two, has weights2 on diagonal metric inputs,
1 on off-diagonal metric inputs, and2 on three-form inputs. The canonical
p0 gauge is preserved by all spatial rotations. For XX use the standard
Euclidean form metric on every copy of X, and the same charge-pair metric.

All source/target maps are the existing covariant component, gamma,
exterior and Euler maps. Their restriction to the timelike gauge is
Spin(10)-equivariant. Each positive Gram therefore commutes with the
compact group. Schur's lemma makes it an identity on each spatial
exterior irrep tensored with a symmetric matrix on its multiplicities.
There are no isomorphisms between different spatial degrees0 through4.
The complete image is determined by five matrices of sizes3,4,4,3,1.

Compute these matrices on the coordinate forms1 wedge ... wedge r,
and independently on(11-r) wedge ... wedge10. Compare every multiplicity
mixing coefficient. This comparison is a convention regression check;
full invariance follows from the preceding map/metric argument, not
from two favorable coordinate samples.

All Gram products are direct int64 sums on the GPU. There are at most
812032 terms per entry and residual numerator magnitude below2^24;
for the established observed seed bounds, XX numerator is bounded by
144072 and XB by432000, giving absolute-product sums below signed i64.
The producer retains these construction bounds and the full raw matrices.
The actual factor bounds are L<=1, M36<=225, b<=2, f6<=3. Product-scale
bounds derive from these exact seed maxima and the320 contracted entries.

Divide each matrix by its integer gcd and compute exact rational RREF
with gcd cancellation and explicit overflow checks. Export the RREF,
rank and kernel, and verify the original normalized Gram annihilates
that kernel. A third family is the sum of the two positive Grams, giving
the union image, not the intersection. No modular rank is substituted
for an exact upper bound.

The v1 full coefficient and independent-dot gates are retained unchanged.
Normal, memcheck, synccheck and replay must match. No scalar-U source map,
all-momentum off-shell auxiliary completion, or algebraic elimination is
established by these fixed-timelike image multiplicities.
