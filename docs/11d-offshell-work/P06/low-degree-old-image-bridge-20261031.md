# Lowest-degree bridge from the old gauge quotient to the rank-120 image

This is a complete negative screen for a small, explicit map family, not a no-go for the rank-120 construction. Let `R=Q[p_0,...,p_10]`, and let the original field presentation be

```text
E_old = Sym^2(V) plus Lambda^3(V) | V tensor S = 231|352.
```

Its polynomial gauge map is `delta h_ab=p_a xi_b+p_b xi_a`, `delta A_abc=(p wedge Lambda_2)_abc`, and `delta psi_a=p_a epsilon`. At any nonzero momentum the field-level quotient is `175|320`. The target is the actual two-constraint rank-120 image `I_sigma`, included in the free scalar-superfield module. A proposed forward bridge `T(p):E_old -> I_sigma` must satisfy `T(p)G(p)=0` identically if it is to be defined on the original gauge quotient. Degree means total polynomial momentum degree of the target coordinates in that free ambient inclusion. No inverse momentum or equation quotient is allowed.

## Exact low-degree result

At degree zero, varying the momentum basis vectors and gauge parameters spans each entire source block: 66 metric, 165 three-form, and 352 vector-spinor coordinates. Consequently every momentum-independent gauge-descending map from the old quotient into **any** target is zero.

At homogeneous degree one, write one target-coordinate metric coefficient as `C_{a|bc} p_a h_bc`, with `C_{a|bc}=C_{a|cb}`. Gauge descent forces its symmetrization in `a,b` to vanish. Symmetry in `b,c` and antisymmetry in `a,b` then give `C_{a|bc}=-C_{a|bc}`, hence `C=0` in characteristic zero. The complete integer coefficient matrix has 726 rows and 726 columns, with 1,331 nonzero entries. It has full rank 726 modulo each of 65,521 and 65,519, so it has full rank over `Q`; the two modular determinants and matrix digest are in `low-degree-old-image-bridge-gate.json`. Zeroing one column drops the rank to 725.

Therefore **no degree-at-most-one polynomial forward map** from the original field-level gauge quotient into the rank-120 image can retain a nonzero metric class. This does not prohibit degree-one gauge invariants from the other blocks: `p wedge A_3` and `p wedge psi` are the familiar first-derivative candidates. Metric retention first requires a degree not excluded by this screen, namely degree two, where linearized Riemann-type curvature exists as a universal target. A map of that curvature into `I_sigma` has not been constructed.

The receipt is produced by `python3 scripts/offshell11/p06_low_degree_old_image_bridge.py`. It is an exact all-momentum polynomial identity, not a favorable evaluation at one point. The target-independent coefficient argument applies to any torsionfree polynomial target included in a free module, so it applies to `I_sigma` without allocating its 7,864,320-dimensional generic fiber.

## Relation to the other gates

- At generic non-null momentum, a direct **surjective Q-equivariant** map from `I_sigma` onto the unchanged `175|320` old quotient, with Q-stable kernel, would make the latter a strict 32-charge quotient. The `32768|32768` Clifford block size rules that out. This does not rule out a reverse map lacking such a module quotient or an enlarged old presentation.
- At generic null momentum the physical `128|128` Euler/gauge module is different from the `175|320` field quotient. A physical `S` submodule is already embedded in the intrinsic `I_sigma/sI_sigma` fiber, but the proved incoming-radical obstruction gives no projection or direct quotient onto it. That null socle is not a bridge retaining all old field classes.
- P04's 20-coordinate degree-one **fermion endomorphism** defect is a separate fixed-law obstruction. The low-degree metric bridge gate neither cancels nor counts those classes. A viable P06 construction must supply at least a degree-two metric-retention channel, a compatible old-class gauge/charge map, and an explicit mechanism for the 20 defect coordinates. Generic image size alone supplies none of these.

This is deliberately narrower than a full `Hom(E_old/I_gauge,I_sigma)` calculation. The degree-two target intertwiners, image-module generator presentation, full charge descent, and physical component/action identification remain open.
