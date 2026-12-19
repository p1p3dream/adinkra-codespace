# A sharper exterior Ward kernel floor and a necessary new-gauge budget

30 November 2026.

The [globally closing exterior construction](physical-fk-full32-exterior-tensor-dilation-20261129.md) reproduces the old kinetic pullback and both old arrows in a polynomial split, with the signed projection and polynomial inverse checked by its compact exact control. Its tensor kinetic still has \(2^{39}\) null Euler modes per parity. Its polynomial Noether kernel is exactly the inherited tensor gauge, so adding more gauge for that unchanged kinetic does not help.

For a **changed** invariant kinetic there is a stronger obstruction than the ungraded central-layer bound. On the underlying exterior space modulo the inherited old gauge, any nonzero null Ward kernel has at least **\(3{,}111{,}680\) modes per parity**. Even allowing additional actual gauge generators, keeping precisely \(128\mid128\) physical modes therefore requires at least **\(3{,}111{,}552\)** new specialized gauge directions per parity. This is necessary, not a proposed gauge construction.

## Graded elimination at the nonzero null fibre

Keep the full exterior Clifford action and inherited ordinary gauge, undoing any polynomially invertible dressing. Allow any even kinetic preserving the Ward identity and annihilating the inherited gauge at both opposite momenta. No assumption on the old kinetic pullback is needed for the lower bound, so in particular it applies if that pullback is required to be exact. It includes all candidate even kinetic operators built from the supercommuting \(D\) derivatives, regardless of degree. Additional gauge, if present, is assumed actual, polynomial and charge-stable and must also be annihilated by the kinetic.

At null the rank of the charge form is 16. The active algebra is \(\operatorname{Mat}_{256}(\mathbb C)\) with simple dimension \(128\mid128\). As in the earlier proof, active chirality times each radical contraction commutes with the active matrix algebra and generates an exterior algebra \(E_N\) on 16 odd generators. The top pairing identifies the descended kinetic as an even intertwiner of the source and the opposite dual target. Both sides are free over \(E_N\). The contraction untwist is an even map, and the active corner may be chosen using an even matrix idempotent. Its image is therefore graded projective; lifting homogeneous generators modulo the nilpotent augmentation ideal \(J\) gives a graded free basis. Source and target have equal ungraded free ranks, as the inherited ordinary gauge ranks are the same at the two opposite momenta.

Eliminate unit entries in the corner intertwiner. Every unit entry has nonzero constant part and lies between generators of the same parity, so all row and column operations can be made homogeneous. The residual square block, of size \(r\), has entries in \(J\). If the kinetic kernel is nonzero then \(r\ge1\).

- For \(r\ge2\), applying the residual to \((J^8)^r\) lands in \((J^9)^r\), so its kernel dimension is at least \(r\binom{16}{8}\ge25{,}740\).
- For \(r=1\) and an even entry, that entry is in \(J^2\). It takes \(J^7\) into \(J^9\), giving at least \(\binom{16}{7}+\binom{16}{8}=24{,}310\) kernel directions.
- For \(r=1\) and an odd entry, its square is zero by supercommutativity in characteristic zero. Its kernel has dimension at least half of \(2^{16}\), or \(32{,}768\).

The lowest possible nonzero corner kernel dimension is thus \(24{,}310\). Restoring the active matrix factor gives \(256\) times that many directions overall. An invertible odd active charge pairs the two kernel parities, giving \(128\cdot24{,}310=3{,}111{,}680\) per parity.

This is sharp at the level of graded single-fibre intertwiners: take one even residual entry equal to a nondegenerate two-form in the exterior algebra, and unit pivots on the remaining matching generators. Writing the two-form as a sum of eight paired wedges, decomposition by singly occupied pairs reduces multiplication to Boolean inclusion matrices on the unblocked pairs. The exact checker obtains kernel \(24{,}310\) with no matrix basis larger than 70. This does not show the existence of a globally Lorentz-covariant kinetic or a paired physical realization attaining the bound.

## Consequences if the actual gauge is enlarged

Let the extra gauge image at the selected nonzero null point be counted modulo the inherited tensor gauge. It lies in the just-bounded kernel, and each parity of the physical Euler space is that kernel modulo the extra image. Thus reaching \(128\) modes per parity requires
\[
 \dim G_{\rm extra,null}^{\bar0},\ \dim G_{\rm extra,null}^{\bar1}
 \ \ge\ 3{,}111{,}680-128=3{,}111{,}552 .
\]
For polynomial gauge generators on the same raw exterior modules, the specialized actual rank cannot exceed generic raw rank. The inherited rank is constant on the nonzero points at issue, so the inequality also bounds the generic extra rank. At generic nonnull momentum the strict full charge algebra is the split complex active matrix algebra of size \(65{,}536\); a charge-stable image has dimension divisible by one full simple, namely \(32{,}768\) per parity. Rounding up gives at least **95 full nonnull charge modules**, or **\(3{,}112{,}960\) extra gauge directions per parity** before specialization.

This does not rule out a larger changed gauge, a changed underlying exterior lattice, or a solution-only physical readout. It does rule out retuning the kinetic on the inherited quotient, and any enlargement below the stated actual gauge ranks on the same regular exterior field modules. In particular a small number of extra full charge modules cannot rescue the null spectrum merely by changing the covariant-derivative coefficients.

The [exact receipt](../results/component_euler_action_signature_20261129/full32-exterior-graded-kernel-floor-exact.json) and [compact checker](../scripts/fk/seal_component_full32_exterior_graded_kernel_floor.py) bind the old null and sign-control receipt and verify the improved sharp algebraic floor and gauge arithmetic.
