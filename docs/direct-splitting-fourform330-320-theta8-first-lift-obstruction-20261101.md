# Strict fourform 330: fixed degree-eight witness fails its first lift

## Scoped theorem

Let $A_8$ be the explicit 28-term, Spin(9)-invariant, scalar-positive zero-momentum symbol in the [sealed symbol note](direct-splitting-fourform330-320-theta8-symbol-witness-20261101.md). In the split null frame, there is **no regular Spin(9)-invariant degree-ten correction** $A_{10}$ satisfying the first momentum equation
\[
P_{320}\partial_\theta A_{10}=-P_{320}(C\!\not p\,\theta)A_8.
\]
This excludes the first local momentum lift of **this fixed $A_8$**. It does not exclude another scalar-positive degree-eight symbol, a different constraint, a nonregular or pole correction, or a physical quotient.

## Complete coupled necessary block

The first derivative maps the 444 degree-ten Spin(9)-singlet channels at radical grades $k=3,4,5,6$ into the 372 degree-nine $W_{320}$ singlets at target grades $j=3,4,5$. Both 84 branches are separate. The [complete target audit](../results/direct_splitting_fourform330_d1_20261031/theta9_target_all372_independent_audit.json), SHA-256 `1c263e7fdd120da0b1a263d7321b1cb328cd37c966f4eb4e3bd8e3fa7ca05fe0`, certifies all six target sectors, their nondegenerate coordinates, and the fixed defect. The [exact matrix receipt](../results/direct_splitting_fourform330_d1_20261031/theta10_coupled_necessary_rank.json), SHA-256 `2a9ffb97dad32306a9cb37ca1cf7e2bf9d8fd93149fa102409c355f6a885a5dd`, binds all 444 columns and the [compressed rational matrix](../results/direct_splitting_fourform330_d1_20261031/theta10_coupled_necessary_matrix.json.gz), SHA-256 `2fdcfc766c346efafb19e932488c7fbce2eaa1f4e9af99ccb6115e39a542e75d`. All paired coordinates lie in a rational real form, so complex coefficients do not alter membership.

One common correction coefficient vector must solve the $j=3,4,5$ equations simultaneously. Exact rational elimination gives source rank 360 and defect-augmented rank 361. More directly, its 138-row rational left separator annihilates every one of the 444 columns but evaluates the fixed defect to
\[
\frac{591955533582336}{11619533}\ne0.
\]
The [independent matrix and separator audit](../results/direct_splitting_fourform330_d1_20261031/theta10_coupled_separator_independent_audit.json), SHA-256 `13bed1a9c50b207d27b059a592bd40b2e4f48ab56502a98cbbd4f565d8dab09c`, independently reassembles all 27,163 nonzero matrix entries, replays the separator and a one-entry mutation, and checks ranks 360/361 at three primes. The [complete 12-dimensional left-nullspace receipt](../results/direct_splitting_fourform330_d1_20261031/theta10_coupled_left_nullspace.json), SHA-256 `7febeac00f0892507e627582c49941a744124e0d02c1d2aee9fefb2eaccc944b`, checks every dual against all columns. Seven duals respond to this fixed defect.

The physical Hodge-paired, charge-dual adjoint transport has direct forward controls on nonconsecutive copy 17: [$k=5,126$ to $j=4,128$](../results/direct_splitting_fourform330_d1_20261031/theta10_direct_k5_126_copy17_j4_128.json), SHA-256 `06e7cc0c2568ddc8b8b0fbebc36aa2e275f6bd4ef0f45f165dc32f45df9b6af5`, matches all target coordinates after 7,624,992 source records; [$k=6,126$ to $j=5,16$](../results/direct_splitting_fourform330_d1_20261031/theta10_direct_k6_126_copy17_j5_16.json), SHA-256 `db0448a34551536c0e815253c598585c0531cc9a2d1ab7123d468e4254fcb21f`, matches after 6,828,160 records. The remaining adjoint families bind exact highest-source receipts and Hodge-sign mutations in their individual image receipts.

## Boundary and next gate

This is a **necessary-block nonmembership proof**, so off-support $j=2,6$ spill cannot repair it. No full degree-ten output construction is required. The conclusion applies only to the fixed 28-term leading symbol. The next finite test pulls the 12 correction-cokernel functionals back along the momentum map on all 280 degree-eight source singlets and compares their rowspace with both $L_{330}$ scalar coordinates, imposing the zero-momentum $P_{320}\partial_\theta$ kernel if needed. Complete $C_\sigma$ membership, intrinsic $\widehat F$ valuation, incoming odd-16 channels, and any off-shell or physical quotient remain open.
