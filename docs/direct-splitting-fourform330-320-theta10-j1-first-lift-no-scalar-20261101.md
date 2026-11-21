# Strict fourform 330: degree-ten $j=1$ scalar cannot first-lift

## Scoped theorem

In the complete 650-dimensional Spin(9)-invariant degree-ten source space of the strict fourform 330 parent, any source admitting a regular first momentum lift through $P_{320}D$ has **zero $j=1$ scalar coordinate** under $L_{330}$. The $j=0$ coordinate was separately excluded. The remaining 15 scalar coordinates and higher leading degrees are open.

## Exact kernel certificate

The [complete zero-momentum symbol matrix](../results/direct_splitting_fourform330_d1_20261031/theta10_full_symbol_rank.json), SHA `2d62c07897018a36d67659289961ffde0528835a454a4d935adef03b20d6a16c`, has 650 source columns, 1,320 real target rows and exact rank 597, leaving a 53-dimensional kernel. The [complete necessary degree-twelve correction matrix](../results/direct_splitting_fourform330_d1_20261031/theta12_j0123_42term_joint_36_84p_84n_126.json), SHA `d3913049fc5309d2ef9b576276732a4ff6026a859d06d6e093aedea57ff9433d`, has all 249 source channels of radical grade $k=0,\ldots,4$, 392 real rows encoding the invariant target grades $j=0,\ldots,3$, and exact rank 185.

Momentum multiplication preserves radical grade in the fixed null frame. The [whole-source exact kernel join](../results/direct_splitting_fourform330_d1_20261031/theta10_full_j0123_lift_kernel.json), SHA `7d99e42061bae4a85fabb623a1a78756b1a1baab25ce48f0abc70be524f59d11`, maps the 53-dimensional $p=0$ kernel into those 392 target rows. Adding its momentum columns raises the correction-image rank only from 185 to 188. The resulting 50-dimensional necessary liftable kernel has $L_{330,j=1}=0$ exactly. It also reconstructs the displayed 42-term source from the full kernel and matches its momentum defect on all 392 rows. The [independent whole-source audit](../results/direct_splitting_fourform330_d1_20261031/theta10_full_j0123_lift_kernel_independent_audit.json), SHA `42603db5e580af8ee6b6c4c8e9d6eeb874bcfe7f811022ea7a1c8b877919e219`, rebuilds the complete symbol, kernel, correction rank and scalar rowspace. The [independent correction-matrix audit](../results/direct_splitting_fourform330_d1_20261031/theta12_j0123_42term_joint_independent_audit.json), SHA `4f296e9c6d87d3a58de1ba41862a54c344527c2269f9f4ba6ec91e0409ce08c9`, separately certifies all 249 columns. The $k=4$ physical action and variance have an [independent direct-forward audit](../results/direct_splitting_fourform330_d1_20261031/theta12_k4_84n_copy0_physical_independent_audit.json), SHA `05537870980551b33a8ef50e4c5527a8a171493bd0234c7bc4a2ae95a99e9ccf`.

Any noninvariant regular correction to an invariant defect can be averaged over Spin(9), preserving the correction equation and invariant scalar functional. Thus the invariant kernel certificate applies to arbitrary regular corrections for this scalar coordinate.

## Boundary

The result is a first-lift necessary obstruction for the fixed projected $P_{320}D$ constraint. It excludes only the $j=1$ scalar coordinate at degree ten. It does not exclude the other 15 scalar coordinates, nonregular momentum dependence, other constraints, strict $C_\sigma$ membership, an intrinsic $\widehat F$ head or a physical quotient.
