# Literal Rarita rows and the normalized complementary-pair target

29 November 2026. The compact quadratic comparison now has literal metric, four-form and Rarita rows in the same source coordinates. Unlike the previous metric and four-form join, it applies the strict Rarita projection before quotienting the three-form potential. An independent run also constructs the two normalized inhomogeneous right-hand sides over the field of 257 elements.

## Rarita readout from the original potential

The raw strict operator applies \((-15I+WT)T^2 C^{-1}/540\) to \(D A_3\), then takes the ordinary momentum curl. The one-form identity \((WT)^2=11WT\) implies that multiplication by \(72I+18WT\) gives \(-2T^2 C^{-1}DA_3\). The compiler checks this inverse relation on **all 5,280** independent raw derivative and three-form slots. It also checks Gaussian field transport, the literal antisymmetric cubic transform and forward/transpose PBW pairings.

All **165 Cartesian three-form components** enter the full checks. In particular a lower-degree gradient part of (A_3) is not dropped before its derivative is taken. The full selections contain 36 Einstein and 96 Rarita output rows; these represent the previously counted vector-spinor coordinate spaces, not samples of the Euler equations. The two largest-degree controls each give rank one independently at 257 and 509.

The first matching three-block joins are:

| Packet | Tested source directions | Exact metric rank | Joint rank at 257 | Matter rank at zero metric, lower bound | Rarita rank at zero metric and four-form, lower bound |
|---|---:|---:|---:|---:|---:|
| Einstein | 255 | 42 | 83 | 41 | 30 |
| Rarita | 958 | 111 | 240 | 129 | 96 |

In the Rarita packet the entire 96-dimensional Rarita row space is already reached while the other two curvatures are zero. The remaining matter deficit in this partial source is in the four-form comparison at zero metric. Neither partial source contains the normalized physical target in the tested field. This does not imply nonmembership for the full quadratic source.

## Independent target, including relative phase

The normalized physical null module is transferred from the reference covector \(e^0+e^1\) to \(e^1-i e^2\) by the exact spin rotation and its vector action. The same rotation identifies the sixteen active Clifford brackets. The radical volume is held fixed; coefficients in the active Weyl basis use the trace pairing with the dual Clifford monomial. The right covector is chosen so that every top-volume curvature component except the selected highest ordinary Einstein or Rarita polarization vanishes. All top-volume rows are substituted, and the independent ranks 44, 84 and 128 are recovered in the three sectors.

The Fock orientation and relative phase are checked independently against the geometric metric derivative and curled four-form descendant. Without the transpose from the stored Fock row convention, the two controls leave 2,816 and 10,368 nonzero residual cells, respectively. With it, both controls vanish. The nonzero target coefficients in the sampled top and bottom bands have the required highest Cartan weight. The resulting matter vectors have 12 nonzero four-form and 25 nonzero Rarita separating entries for Einstein, and 33 and 84 for Rarita. Both cross-metric targets are exactly zero.

## Characteristic-zero acceptance

The complete quadratic inventories are 930 Einstein and 2,663 Rarita source directions over full polynomial coefficient fibres. A modular solution alone is not a characteristic-zero certificate. If the literal rank at zero metric exhausts the 53 or 138 matter rows, the rank ceiling and the nonzero field minor prove surjectivity in characteristic zero. The highest-coefficient source bases are reductions of the polynomial source kernels because their signed stabilizer and normal-gate ranks reach the independent characteristic-zero dimension counts. The row minors therefore certify reachability with actual frozen-source columns, rather than an enlarged pointwise source.

[Source, literal curvature and normalized target receipts](../results/fk_eq40_20261031/physical-fk-frozen-opposite-pair-highest-20261120/). This comparison concerns the arbitrary-coefficient reachability defect of \(F\) on the selected equation complex. It does not construct an independent off-shell \(K\).

### Complete Einstein packet

All 930 quadratic Einstein source directions contribute to the same literal packet. The metric rank is 68; the metric-plus-four-form rank is 85; the three-block rank is **121 of 121**. The determinant of the independently selected 121-column minor is **110 modulo 257**. Appending the normalized physical target leaves the rank unchanged, and a 113-term field coefficient vector reproduces every entry. The complete row rank is also a characteristic-zero certificate: it lifts the required Einstein matter packet with zero cross-metric curvature, without assuming that the modular coefficient vector itself lifts. [Full Einstein join and witness](../results/fk_eq40_20261031/physical-fk-frozen-opposite-pair-highest-20261120/Einstein-complete.J1ziLZCa/physical-membership-257.json).

### Complete Rarita packet

On all 2,663 quadratic Rarita inputs, the stacked metric and four-form matrix has **rank 218 of 218**, with a determinant of **224 modulo 257**. The earlier sealed 958-column source occurs verbatim inside the complete packet, with each band and basis hash checked. It already supplies all 96 strict Rarita rows while both metric and four-form vanish. Consequently any desired metric and four-form can first be lifted on the full source, then the strict Rarita output can be corrected using the smaller source without changing either earlier curvature. This proves **full characteristic-zero rank 314**, independently of the separate full replay. [Nested Rarita certificate](../results/fk_eq40_20261031/physical-fk-frozen-opposite-pair-highest-20261120/Rarita-complete.ocW1m96j/nested-exact-surjection-257.json).

The direct replay also finished, applying all 96 strict Rarita rows to every one of the 2,663 inputs via 5,162 form-word pairs. The full 314-row minor has determinant **41 modulo 257**, and the normalized target leaves rank unchanged. An explicit 302-term field witness reproduces all 314 entries. [Direct Rarita packet](../results/fk_eq40_20261031/physical-fk-frozen-opposite-pair-highest-20261120/Rarita-complete.ocW1m96j/physical-membership-257.json) and [independent direct quadratic seal](../results/fk_eq40_20261031/physical-fk-frozen-opposite-pair-highest-20261120/sharp-universal-quadratic-direct-20261129.json).

### Sharp arbitrary-coefficient reachability bound

The [actual frozen reachability defect](physical-fk-frozen-arbitrary-base-universal-test-20261120.md) is killed uniformly by \((q)+\mathfrak m^2\), and \(\mathfrak m\) does not suffice. The two characteristic-zero matter surjections above finish the remaining quadratic membership tests at the complementary pair. The polynomial source inventory and normal extension certificate transport them to the full null-pair identity. The [quadratic metric lifts](physical-fk-frozen-universal-membership-packets-20261120.md) and the [quadratic Maxwell factorization](physical-fk-frozen-universal-dual-split-20261120.md) supply the other terms; the vertex Weyl summand is already killed by first powers. The universal coefficient module transfers this result to arbitrary central coefficient modules. The existing 44 independent first-jet Einstein counterexamples on a null line of dual numbers establish sharpness. [Exact joint seal](../results/fk_eq40_20261031/physical-fk-frozen-opposite-pair-highest-20261120/sharp-universal-quadratic-20261129.json).

This closes the exponent-two-versus-three question for the unchanged extraction and selected curvature equations. It does not show unrestricted off-shell curvature coverage or lift the independent ordinary matter gauges. The missing gauge module remains an [all-order obstruction](physical-fk-frozen-strict-missing-gauge-module-20261119.md) in the same frozen source.
