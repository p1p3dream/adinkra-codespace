# Hook-parent degree-three head: null-symbol lift through degree seven

> **Regularity supersession, 17 November 2026:** The displayed head fails the complete first-order target-degree-zero-through-two gate. Its null-symbol and leading scalar-image calculations remain valid, but it cannot be promoted to a regular source in the tested category. See the [complete low-band obstruction](direct-splitting-hook429-k3-first-s-low-band-obstruction-20261117.md).


Date: 17 November 2026.

The displayed parity-eligible mixed degree-three head in the fixed physical-factor old vector/four-form plus tracefree 429-hook scalar parent has an exact projected `s=0` null-symbol lift through target degree seven. This extends the [degree-six continuation](direct-splitting-hook429-k3-k6-symbol-lift-20261117.md). The same head has a nonzero leading degree-three scalar-14 image-selector pairing. Neither result establishes a complete regular source or an off-shell supergravity multiplet.

## Degree-seven gate and repair

The [degree-seven active audit](../results/direct_splitting_hook_parent_320_20261116/hook429_k7_active_cokernel_v1.json), SHA `fe8aac81c6e0ce0e285036c407711fbadcc60b618a130dbc52a9561f6228d3eb`, joins 41 old and 56 hook degree-seven source columns against 54 target rows. The exact rank is **52**, confirmed at two Gaussian primes. The two active-cokernel functionals are `21*row14+11*row15` in weight `[3,1,1,1]` and `row34` in weight `[3,3,3,1]`.

The [targeted hook wedge](../results/direct_splitting_hook_parent_320_20261116/hook429_k6_targeted_k7_wedge_v1.json), SHA `5c0abc694824b5260091547992500d646fdbebe79b3ed78139d37caa98684c77`, evaluates the 13 hook columns occupied by the first saved degree-six correction on both functionals. The archived old wedge is included. With the full Gaussian-rational correction coefficients, both fixed-correction pairings are nonzero and imaginary. A preliminary calculation that dropped those imaginary coefficients was rejected; it is not an obstruction certificate.

The [full hook wedge](../results/direct_splitting_hook_parent_320_20261116/hook429_k6_full_k7_wedge_v1.json), SHA `ebabe39627dab958203e951c111dd95d0a57b04593914365c28660489dba8f02`, supplies all 48 hook columns in all 54 target rows and replays the targeted functionals. The [active-null repair](../results/direct_splitting_hook_parent_320_20261116/hook429_k3_k7_targeted_symbol_repair_v1.json), SHA `ec030a2bebeae7b15574753198978804db3a71eff9356847cd93a354fbd9c456`, then tests the complete 41-dimensional degree-six active kernel. Its two-function wedge response has rank **2**. An exact adjustment kills both degree-seven cokernel pairings while preserving all 46 degree-six equations. The joined degree-six active-plus-wedge rank is 46 at two Gaussian primes.

Finally, the [full degree-seven lift](../results/direct_splitting_hook_parent_320_20261116/hook429_k3_k7_full_symbol_lift_v1.json), SHA `8ffd4eb058939cbe292aa18dc4128a3eb52cc352a0bd69277492e1926fc81c82`, assembles the adjusted degree-six wedge in every target row. It has support 45, vanishes on both active-cokernel functionals, and is canceled by an explicit degree-seven correction with **36 old and 14 hook coordinates**. The complete 54-row degree-seven residual is zero.

## Boundary

The degree-seven correction can wedge into degree eight. The first-order `s` target degrees two and three were previously canceled, but higher `s` bands and the complete regular polynomial equation remain untested. Componentwise `C_sigma` membership, incoming odd-16/gauge descent, physical quotient, and off-shell field equations remain open. The next decisions are the degree-eight symbol gate and the missing higher `s` equations. A positive leading scalar image does not replace any of them.

## Next symbol gate identified

The [degree-eight active audit](../results/direct_splitting_hook_parent_320_20261116/hook429_k8_active_cokernel_v1.json), SHA `0a95318999e69c308e4833c662bd9a5ae78f63f1d5d96270328cecb341388c48`, now assembles the 56 by 107 old-plus-hook active matrix. Its exact rank is **49**, with seven displayed cokernel functionals and agreement at two Gaussian primes. The degree-seven-to-eight hook wedge has not been computed, so no degree-eight pass or obstruction is claimed. This gate should be weighed against the still-missing higher `s` equations before investing in another full symbol lift.

## First-order near-null bands four and five

The [first-order triangular surjectivity certificate](../results/direct_splitting_hook_parent_320_20261116/hook429_k3_first_s_degree45_surjectivity_v1.json), SHA `0bc79ca45e2019af90600bfecdccd95452890aa4c2a905a4f98ae41437c28000`, proves that new degree-four and degree-five source corrections can cancel **arbitrary** first-order `s` residuals in target degrees four and five, without changing the previously canceled target degrees two and three. The degree-four active map is onto, rank 32 of 32. The degree-five active map has rank 37 of 38 and one cokernel functional. A known degree-four active-null vector has nonzero response `1029105` on that functional. Consequently the triangular joined map `[A4,0; W4,A5]` has full rank **70 of 70**. This is an existence theorem for those two bands, not an explicit chosen first-order correction. Its corrections can create higher target-degree residuals, and the full regular `s` equation remains open.

## First-order near-null bands through degree seven

The preceding degree-four/five existence argument extends by the same triangular mechanism. The [four-band surjectivity certificate](../results/direct_splitting_hook_parent_320_20261116/hook429_k3_first_s_degree47_surjectivity_v1.json), SHA `6f339fdc93f4df84c9c75c80d3fa2e0d1a039cc977e510f836704898bf9fa5ff`, records active ranks `32,37,44,52` on target-band dimensions `32,38,46,54`. The successive wedge maps from active kernels onto the next cokernels have ranks `1,2,2`. Hence the first-order `s` correction map from source degrees four through seven onto target degrees four through seven has rank **170 of 170**. It solves any residual in those bands while leaving the already canceled first-order target degrees two and three unchanged. This is a rank/existence statement only: chosen coefficients, target degree eight, and all second-order `s` bands remain open.
