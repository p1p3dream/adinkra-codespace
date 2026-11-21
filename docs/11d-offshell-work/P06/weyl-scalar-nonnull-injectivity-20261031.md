# Generic non-null metric quotient: Weyl plus scalar is injective

This is an **ambient curvature feasibility screen**, not a map into the constrained rank-120 image. At `p=e0` with `p^2=-1` and signature `(-,+,...,+)`, the 11 metric gauge columns `h=p sym xi` span exactly the `h_00,h_0i` coordinates. The 55 spatial symmetric coordinates `h_ij`, `1<=i<=j<=10`, are a complete gauge-quotient basis.

For each basis vector, `scripts/offshell11/p06_weyl_scalar_injectivity.py` computes the exact linearized Riemann tensor, its Ricci and scalar traces, and the integer Weyl numerator

```text
90 C_abcd = 90 R_abcd - 10 (g wedge Ricci)_abcd
                          + R_scalar (g wedge g)_abcd.
```

The Weyl matrix uses all 1,540 independent pair-symmetric `R_ab|cd` coordinates. Exact modular ranks at both 65,521 and 65,519 are:

| Map from the 55 metric quotient coordinates | Rank |
| --- | ---: |
| Full linearized Riemann | 55 |
| Weyl alone | 54 |
| Weyl plus scalar curvature | **55** |

The rank 55 lower bound modulo a prime is also the rational upper bound, so the combined map is injective over `Q`. For Weyl alone, the spatial conformal class `h_ij=delta_ij` is an explicit rational kernel vector. Its scalar curvature is `-20`, so the scalar channel removes precisely this one-dimensional kernel. The modular rank 54 and this kernel prove exact rational Weyl rank 54. All 11 metric-gauge basis columns give exactly zero Riemann, Weyl, and scalar output.

Mutation checks are discriminating: changing the Weyl Ricci coefficient from `-10` to `-9` makes the conformal vector nonzero in 55 output rows and raises its matrix rank to 55, while deleting the scalar row drops the correct combined rank back to 54. The complete deterministic receipt is `weyl-scalar-nonnull-injectivity.json`.

The result says the two **abstract ambient** `theta22` target types `02000` (Weyl) and `00000` (scalar) would be enough to retain the 55 generic non-null metric gauge classes **if both actual coefficient maps survive in the target**. It does not establish either channel in `I_sigma` at the required image grade, an inverse local metric potential, strict 32-charge closure, null physical-socle retention, or cancellation of P04's 20 fermion defect coordinates. At null momentum the scalar curvature of a transverse traceless physical graviton vanishes, so this non-null injectivity result is not a null physical extraction.
