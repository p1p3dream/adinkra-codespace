# Regular coupled source through second momentum order

**Scope.** This is one Spin(9)-invariant scalar-led formal source for the coupled four-form/vector parent. It establishes the complete projected source equation through momentum order two over the split transverse polynomial line. It does not establish a full constrained source, a physical image, a gauge quotient, or off-shell irreducibility.

Let `p=t(v1+s w1)` and use the integral regular 32-theta module with

```text
D(p) = partial_theta - t C Gamma(v1+s w1) theta.
```

The source has the diagonal form `U=U2+t U4(s)+t² U6(s)`, where the subscript is theta degree. The coupled equation is `P320[T330(U4-form)+D(Uvector)]=0`, with the saved normalization `P320=11I-gamma trace`. Each coefficient is a Spin(9) singlet. The first theta-two source is the archived scalar-positive line, joined to regular theta coordinates by `f_ij=-J_ij`. Its ordinary-derivative residual vanishes on the complete 320 target, and `L330(U2)|theta=0=2112`.

## First correction

The two first-direction correction manifests are explicit regular theta-four sources. In the common integer normalization,

```text
U4(s) = (V_manifest + 2s W_manifest)/5760.
```

The `v1` manifest has 142,368 four-form and 528 vector terms; the `w1` manifest has 134,816 four-form and 528 vector terms. Each cancels the full 11,952-cell first-momentum defect in its direction. Direct-source replays of the combined polynomial at `s=2` and `s=-1` are zero on all 21,792 reached projected target coordinates. Because both the defect and correction are linear in `s`, the first-order equation vanishes coefficientwise for every `s`.

The first-lift correction accumulators have a conservative component bound of `61,907,435,520`, below `2^53`, so the integer-valued complex arithmetic is exact on these runs. This bound is not transferred to later recurrences.

## Second-order defect and correction

The second-order defect is `P320 D1(v1+s w1) U4(s)`, a theta-five polynomial of degree at most two in `s`. Its complete invariant target has dimension 88. The saved physical target frame gives 88 injective coordinate rows, and the ordinary theta-six correction map has 119 invariant source channels and exact image rank 87.

A source-adjoint query evaluated the defect at all 88 target coordinates at each of `s^0,s^1,s^2`, querying only 316 unique raw target cells. At `s=0`, every queried cell is the negative of the archived fixed-null second defect. The sign is required: the regular derivative uses `-C Gamma(p) theta`, while the archived second-defect convention uses the opposite odd momentum action on the theta-four correction. The primitive 34-term cokernel covector responds zero at all three powers.
An independent *forward* sparse-derivative replay checks the same 88 coordinates at `s=2` and `s=-1`. It filters the two theta-four payloads to 1,488 source terms that can reach the 34 queried theta-five masks, then makes 16,552 nonzero query contributions per holdout. Every coordinate equals the polynomial predicted by the source-adjoint query. This checks the mixed transverse coefficients by a different traversal direction.

The zero-cokernel result was strengthened to an exact solve. Fraction-free Gaussian elimination selected 87 independent theta-six source columns and found a rational correction in **10, 22, and 9 nonzero channels** at the three powers of `s`. Every coefficient is real rational and every selected channel is a four-form channel; no vector theta-six channel is needed for this particular solution. Direct rational substitution zeros all `3 x 88 = 264` invariant target equations.
An independent arithmetic audit rechecks the 87-column rank over `F_1000003[i]`, all 119 exact left-cokernel pairings, and all 264 rational correction equations. A one-coefficient change has an explicit nonzero target row. The audit uses the saved matrix entries, so it is independent of the fraction-free solver but not a new construction of the 119 source maps.

This is also a full-target statement, not merely a sampled-coordinate result. The theta-two source, both first-correction manifests, the momentum directions, and the theta-six basis maps are Spin(9)-invariant. The coupled projected operator is equivariant. Hence each second-order defect lies in the 88-dimensional invariant target. The saved 88 physical coordinate rows form an injective frame on that target. Zero at every row is therefore zero at every projected target coordinate. No dense target replay is needed for this implication.

The resulting formal source satisfies the complete projected equation through `t²` for every `s`. A full regular theta-six payload would be useful for a fresh third-order forward replay, but its absence does not weaken the second-order equality: each theta-six source column is already defined by the sealed lowering construction, and the exact coefficients are recorded.

## Connection to the existing cubic certificate

The [archive bridge](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_regular_archive_bridge_v1.json) compares every nonzero coefficient with the earlier transverse construction. The regular theta-four correction is identical to the archived representative in both momentum directions, eight channels each. The regular theta-six correction is the negative of the archived representative in all 10 fixed, 22 mixed, and 9 pure transverse channels. This is the expected alternating convention: the archived second jet becomes the negative regular theta-two coefficient, while the odd momentum action changes sign and the ordinary theta derivative does not. The archived cubic binder uses precisely those three second-order representatives and certifies zero full-coordinate residual for all four third-order powers of `s`. Thus the current second-order regular solve reconstructs the existing polynomial branch rather than creating a new branch. The archive bridge is a coefficient identity and provenance check, not an independent regular theta-eight replay.

## Remaining gate

The finite scalar-led diagonal ansatz stops at order 15. The matching archived branch is closed through order three. The [complete fourth-order separator](direct-splitting-coupled-vector-320-fixed-cubic-no-fourth-lift-20261114.md) now excludes any polynomial fourth-order correction to that **fixed cubic representative**: its `t⁴s³` defect pairs nontrivially with an exact dual annihilating all 417 relevant invariant correction channels. Thus that representative cannot continue to orders five through fifteen. A different cubic representative or leading source remains possible. Even a complete source would still require the intrinsic `Fhat` scalar/odd-16 lattice, null rotations, gauge descent, and off-shell closure. The nonzero constant `L330` value cannot be promoted to a physical-head claim from this second-order source alone.

The fixed cubic representative takes the obstructed side of the finite dichotomy. The fourth-order no-lift does not quantify over cubic kernel shifts: those may change the defect while preserving lower-order closure. Any alternative continuation must account for that homogeneous freedom rather than reuse the failed representative. The old exact null symbol would make a completed scalar-positive source a useful pointwise image witness, but not automatically the valuation-three physical scalar line or a physical off-shell head. This does not cover other leading sources or non-diagonal constructions.

## Evidence

- [Regular theta-two adapter](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_regular_theta2_adapter_v1.json), SHA `389818e7a8f5716adea5b1201736ceb39eae2e22d495121acb71ff0e44bd5c44`.
- [Regular theta-three defect replay](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_regular_theta3_defect_replay_v1.json), SHA `61fb70e3483b7a641aed7d9d3c4699588a953ee2d4946e266f1d20138874fb17`.
- [Polynomial first lift](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_regular_first_lift_polynomial_v1.json), SHA `30c77fe0fd16782296232d771de6a67a56b6e60281e7b0d78139153b5581e316`.
- [First-lift exactness bound](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_regular_first_lift_exactness_bound_v1.json), SHA `63c06479b55bf8253b3542ebf1dde08d6135b2a2963f7ce02ba358c68000f950`.
- [Second-order invariant defect](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_regular_second_defect_lowtype_v1.json), SHA `33a8bf6c7c874fec63714d3f4f9d91fe376c2202ec3a3072a541ed7be48d00d9`.
- [Independent forward defect audit](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_regular_second_defect_forward_audit_v1.json), SHA `ffae4729d7ccd70634186bfd656788806310b3e2e3d004e31018353cee4fbf7e`.
- [Exact second-order coefficients](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_regular_second_lift_exact_v1.json), SHA `981f59ba9cd153fcbf10cb997514f7058d8f097ab93700061baf7ab9404cec99`.
- [Independent arithmetic audit](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_regular_second_lift_independent_v1.json), SHA `4b110052076c650e4202a3e6b4c924da168341b86ba44db6d06877f80fb7468e`.
- [Full-target representation binder](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_regular_second_lift_full_target_v1.json), SHA `4f3cff2774cd8c1cfec9f057ace348adb9fc19cfdbccf9ab74fa18ff9e207a59`.
- [Regular-to-archive coefficient bridge](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_regular_archive_bridge_v1.json), SHA `4d3c7c609901138cf160c6571c8a02c24998d91e3044a85e13fe0c4f8d278b38`.
