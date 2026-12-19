# Quadratic metric bridge: complete source channels, missing image grade

The preceding P06 gate proved that an all-momentum gauge-descending map from the old metric field to the rank-120 image cannot begin at momentum degree zero or one. At degree two the complete universal answer is the linearized algebraic Riemann tensor, **not** a reconstruction of the metric potential.

Let `V` be the eleven-dimensional vector representation, `h in Sym^2 V`, and `p in V`. The quadratic coefficient space is `Sym^2 V_p tensor Sym^2 V_h`, dimension `66*66=4356`. Its exact `GL(11)` decomposition is `[4] (1001) plus [3,1] (2145) plus [2,2] (1210)`. Gauge variation `h -> h+p sym xi` maps the first two Young summands onto `Sym^3 V tensor V`; the complete kernel is the `[2,2]` curvature symbol. The Riemann tensor may be written, up to a common scalar, as

```text
R_abcd = p_a p_c h_bd - p_a p_d h_bc - p_b p_c h_ad + p_b p_d h_ac.
```

It has both pair antisymmetries, pair exchange symmetry, the first Bianchi identity, and zero response to `h=p sym xi`. Conversely every degree-two gauge-invariant linear symbol factors through this tensor. The complete gauge-descent coefficient matrix has 3,146 rows, 4,356 columns, and 7,986 nonzero integer entries. Its rank is 3,146 modulo each of 65,521 and 65,519, proving rational kernel dimension exactly **1,210**. Under `Spin(11)`, those coordinates split into one Weyl `02000` of dimension 1,144, one traceless Ricci `20000` of dimension 65, and one scalar curvature `00000` of dimension 1. The scalar is proportional to `p_a p_b h_ab-p^2 tr(h)`. These are **curvature** channels; none is an inverse local metric potential.

## Ordinary scalar source at theta level 22

The saved, dimension-checked scalar-superfield exterior inventory has one `02000`, one `00000`, and no `20000` at literal theta level 22, by Hodge duality with level 10. Therefore the **abstract Lorentz-equivariant gauge-invariant** degree-two map space from the full metric into that ambient coefficient level has dimension exactly **two**: Weyl and scalar curvature. The 935 `40000` in the ambient inventory is not a gauge-invariant metric channel. This is a complete representation multiplicity statement for the declared ambient level, not two normalized executable Clebsch maps.

The scalar-curvature channel vanishes on a null transverse traceless physical graviton. The Weyl channel is the only one of these two that can see that screen polarization. The historical quartic Weyl coefficient producer failed its declared Lorentz variance and cannot be reused as a certified target map. The later 32-label source/formal bridge resolves the interface, but its separate finite theorem excludes **unit physical-socle retention** by any unrestricted polynomial tracefree-metric insertion into the ordinary scalar parent. That theorem does not assert that every degree-two Weyl map to every image fiber is zero.

## Why the rank-120 target remains unbound

With the repository's doubled grading `deg p=2`, `deg theta=-1`, a `p^2 theta^22 h` source term has degree `4-22=-18` relative to a degree-zero metric. The normalized `Fhat120` operator has degree 32. A bridge factoring through it would land in **image degree 14**. The saved rank `7,864,320` and generic `Spin(10)` type 120 do not supply a `Spin(11)`-graded generator or relation inventory for `I_sigma` at degree 14. In particular, the one Weyl and one scalar copy in the **ambient input theta22 level** cannot be counted as copies in the **output image degree 14**. The operator mixes literal theta level and momentum powers, and imposing both source constraints and taking its intrinsic image can remove or shift a channel.

The exact missing interface is a graded presentation or a direct exact image calculation for the two normalized ambient source channels:

1. Construct the correctly joined scalar and Weyl `theta22` source embeddings with the sealed source/formal label variance, including their normalization.
2. Test each against both `M_sigma` and `N_old`, or supply a certified constrained preimage. The generic rank alone does not prove membership.
3. Apply `Fhat120`, reduce kernel relations, and certify the resulting image-degree-14 `00000` and `02000` multiplicities with explicit equivariant coordinate maps. A nonzero generic image is not a unit intrinsic-null class.
4. If a channel survives, test old metric-gauge descent, full-charge compatibility, and its relation to the P04 20-coordinate fermion defect. No such implication follows from the Weyl representation alone.

`python3 scripts/offshell11/p06_degree2_metric_target_gate.py` produces `degree2-metric-target-gate.json`, checking the complete gauge-descent rank, hook dimensions, orthogonal curvature dimensions, and pinned theta22 multiplicities. This is a precise representation/grade gate. No large GPU job or physical bridge is claimed.
