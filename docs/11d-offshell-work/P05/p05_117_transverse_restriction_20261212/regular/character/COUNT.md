# Why the invariant space has dimension 50

This supplies the dimension used by the [ambient rank-49 argument](../ambient/AUDIT.md). The [older derivation](../../../p05_117_gauge_complex_diagnostic_20261210/original/witness-tests/clifford/PROOF.md) and its [character calculation](../../../p05_117_gauge_complex_diagnostic_20261210/original/witness-tests/clifford/count.py) count both geometric sheets together. The reflection interchanges the two sheets and commutes with GL₄, so projection to one sheet identifies the odd eigenspace with a single copy. Below we work on that copy directly, over a split characteristic-zero field.

Let V be the nine-vector, Σ the sixteen-spinor, X the 128 vector-spinor, and T the 432 two-form spinor, both gamma-traceless. In the representation ring,

    X = (V - 1)Σ,       T = (Λ²V - V)Σ.

These are the gamma-trace subtractions: the traces removed have dimensions 16 and 9·16. For the four paired transverse directions write V = 1 + W + W* with W the defining four. The restriction of Σ is the exterior algebra of W times a common inverse square-root determinant twist (on the spin cover). X is self-dual. Thus we need dim Hom(X,X) + dim Hom(X,T) on restriction, and can suppress the same twist on both sides of Hom. We must **not** discard the central weight.

With S = Σᵢ ΛⁱW, the untwisted characters are

    X' = (W + W*) S,
    T' = (Λ²W + W W* + Λ²W* - 1) S.

Start with weights (1 repeated i times, then zeros), i = 0,...,4. Multiplication by an exterior power of W adds 1 to the chosen number of distinct positions, retaining dominant results; use subtraction for W*. This is the exterior Pieri rule. On the ordered support of X' the multiplicities are:

    X'   1 1 1 2 1 2 1 2 1 1 1 1 1
    T'   1 1 2 2 2 3 1 2 1 1 2 2 1

The [weight labels and exact output](count.log) give the two dot products 22 and 28. This proves dim (X ⊗ (X + T))^GL₄ = **50**. No sampled row enters this count.

Independently, [count.rs](count.rs) builds the actual torus characters with doubled weights from the nine vector weights and sixteen spin signs. It multiplies each product by the positive-root denominator ∏(1 − e^(-α)) and takes dominant coefficients, once for GL₄ and once for Spin(9). The component dimensions reconstruct 16,384 + 55,296 = 71,680 on both paths. The GL₄ trivial coefficient is 50; restricting only to SL₄ gives 82, and torus weight zero gives 1,088. There are 21 distinct Spin(9) types, 50 copies with multiplicity. The proof uses the GL₄ calculation directly, not an assumption about fixed vectors per irreducible.

Consequently the [existing 49-minor](../ambient/README.md) leaves at most one invariant kernel direction. The nonzero marked tensor supplies one. Passing from the invariant kernel to the global kernel uses the separate [fixed-vector argument](../gl4/README.md) and equivariance of the entire count-three map, not equivariance of a sampled row. This is not the rank-50 test that also imposed the ordered product.

Reproduce with `sh check.sh`. No matrix, physical coefficient or rank calculation is repeated.
