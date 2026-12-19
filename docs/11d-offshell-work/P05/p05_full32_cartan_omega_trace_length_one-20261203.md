# The selected trace spinor has exact length one on the pinned trait

**Result.** The literal trace class \(P_{16}[R(\delta)\omega]\) is nonzero and is annihilated by \(\delta\). Its annihilator on the pinned unramified trait is exactly \((\delta)\). The selected gamma-traceless class is [zero throughout the same trait](p05_full32_cartan_omega_traceless_full_trait-20261203.md). These statements are about the actual charge images of the selected torsion generator, not all Cartan spinor cohomology.

## Explicit regular annihilation primitive

Bind the same \(z,u,\omega=Du\) as in the [changed vector complex](p05_full32_cartan_changed_vector_complex-20261203.md), with \(t=z+\delta u\) and \(d(\delta)t=\delta^2\omega\). Write \(d(\delta)=d_0+\delta D\) and \(R(\delta)=R+\delta M\) in the pinned normal. Let \(P_{16}\) be the compact trace projection in the actual spectator tensor.

Solve the null cleanup equation \(d_0a=P_{16}Rz\) in the genuine ghost-one count-one cochains. The joint compact input basis has bidegrees \((12,3)\), and the exact equation has rank 12. The receipt gives the solve coefficients before trace projection. Define
\[
 p_0=Da-P_{16}(Ru+Mz),\qquad p_1=-P_{16}Mu.
\]
Then
\[
 \delta(p_0+\delta p_1)=d(\delta)a-P_{16}R(\delta)t.
\]
Anticommutation of the spacetime radical charge with the differential yields \(d(\delta)(p_0+\delta p_1)=\delta P_{16}R(\delta)\omega\). The checker independently verifies each polynomial coefficient on the dense Cartan orbit:
\[
  d_0p_0=0,\qquad Dp_0+d_0p_1=P_{16}R\omega,\qquad Dp_1=P_{16}M\omega.
\]
The leading trace cochain is matched by digest to the [nonboundary certificate](p05_full32_cartan_omega_radical_trace-20261203.json). If its regular class were a boundary, reducing at \(\delta=0\) would contradict that certificate. Because the trait is local with parameter \(\delta\), the nonzero class killed by \(\delta\) has precisely length one.

No earlier rank panel or gauge-only recursion is used. The length statement does not assert that the two compact types alone give an extension of the old action on cochains, a kinetic pairing, or an off-shell completion.

[Checker](../../../scripts/offshell11/p05_full32_cartan_omega_trace_length_one.py) and [exact receipt](p05_full32_cartan_omega_trace_length_one-20261203.json).
