# A forced mixed scalar relation after adjoining the 429 hook

Date: 16 November 2026.

## Statement and scope

In the fixed physical-factor source category used for the coupled vector/four-form 320 constraint, adjoin one tracefree Young hook (H_{429}\subset V_{11}\otimes\Lambda^2V_{11}). Use its unique Lorentz-equivariant first-derivative arrow

\[
J(H)_a=C\Gamma^{bc}D H_{a;bc}
\]

into the gamma-traceless vector-spinor target. At generic near-null momentum, the enlarged Spin(9)-scalar projected constraint has a **nonzero mixed source kernel**: its old-vector/four-form projection has dimension at least **38** over the momentum-function field, already within source radical degrees zero through six. This follows from a hook-image rank lower bound of **126** in a 220-dimensional low-degree target, not from a favorable sampled kernel. At the null special fibre, the low-degree old/hook target-image intersection also has dimension at least **38**. A subsequent [low-degree calculation](direct-splitting-hook429-low-degree-regular-identity-20261116.md) extracts one explicit mixed polynomial identity with a nonzero old null-leading component. A nonzero intrinsic physical field-equation readout remains unproved.

## Exact coefficient inputs

The [degree-zero physical tensor calculation](../results/direct_splitting_hook_parent_320_20261116/hook429_k0_physical_operator_v1.json), SHA `bbe63e57c09118520bae7624827cf92a9a3cba3750d4e735e6c57d82f63ffe92`, maps one of the two 429 scalar lines to target scalar line zero with coefficient (185856i), with exact equality on all 90,112 tensor cells and zero raw gamma trace. The [old-image separation check](../results/direct_splitting_hook_parent_320_20261116/hook429_k0_old_image_separation_v1.json), SHA `cab1f5c1b9ddd2f6d74f5686b906c1b10508dda11a00c18917baab30fd24b23e`, shows that this line alone adds one target-image direction, rather than giving an old/hook overlap.

The degree-one hook source has a [nine-line exact spinor-highest basis](../results/direct_splitting_hook_parent_320_20261116/hook429_k1_spinor_highest_v1.json), SHA `22eb9d531deadb372e42a2bc18d3dd630cbc03b2f7483c5b30451461df0d371c`, obtained by imposing Spin(9) raising, hook Young and metric trace, and physical vector-spinor gamma trace on 1,251 ambient weight columns. Its [complete degree-one scalar descendants](../results/direct_splitting_hook_parent_320_20261116/hook429_k1_scalar_basis_v1.json), SHA `de8993bbaba0610d7375c165ccb794c56385dfcac13bdf775963ff2f0d7552c3`, pass all four raising equations and 45 alternate lowering routes.

For each radical degree through six, the factor-highest source bases independently reproduce the character multiplicities. Each physical-frame active-factor image is then compared with the complete existing target highest basis on every (11\cdot32\cdot128=45,056) tensor component per source column. Rational coefficients are accepted only after exact integer-range full-tensor equality, and their ranks are computed with exact rational elimination. The degrees and ranks are:

| Radical degree | New hook scalar lines | Active diagonal rank | Physical coefficient receipt |
| ---: | ---: | ---: | --- |
| 0 | 2 | 1 | [degree zero](../results/direct_splitting_hook_parent_320_20261116/hook429_k0_physical_operator_v1.json) |
| 1 | 9 | 7 | [degree one](../results/direct_splitting_hook_parent_320_20261116/hook429_k1_active_factor_v1.json) |
| 2 | 16 | 12 | [degree two](../results/direct_splitting_hook_parent_320_20261116/hook429_k2_active_factor_v1.json) |
| 3 | 24 | 19 | [degree three](../results/direct_splitting_hook_parent_320_20261116/hook429_k3_active_factor_v1.json) |
| 4 | 32 | 23 | [degree four](../results/direct_splitting_hook_parent_320_20261116/hook429_k4_active_factor_v1.json) |
| 5 | 40 | 30 | [degree five](../results/direct_splitting_hook_parent_320_20261116/hook429_k5_active_factor_v1.json) |
| 6 | 48 | 34 | [degree six](../results/direct_splitting_hook_parent_320_20261116/hook429_k6_active_factor_v1.json) |
| **Total** | **171** | **126** | |

The abstract highest-basis receipts for degrees two through six are [k2](../results/direct_splitting_hook_parent_320_20261116/hook429_k2_even_highest_v1.json), [k3](../results/direct_splitting_hook_parent_320_20261116/hook429_k3_odd_highest_v1.json), [k4](../results/direct_splitting_hook_parent_320_20261116/hook429_k4_even_highest_v1.json), [k5](../results/direct_splitting_hook_parent_320_20261116/hook429_k5_odd_highest_v1.json), and [k6](../results/direct_splitting_hook_parent_320_20261116/hook429_k6_even_highest_v1.json). The full 514-column hook matrix has **not** been assembled.

## Why the rank bound is global

At (s=0), the universal regular radical derivative has an active term preserving radical degree and a wedge term raising it by one. The first (s)-linear contraction lowers degree but vanishes at (s=0). In increasing radical-degree order, the hook scalar matrix at (s=0) is block lower triangular. Spin(9) equivariance makes each diagonal degree block a direct sum over irreducible weights. Its rank is therefore bounded below by the sum of the exact active-factor ranks above.

The [aggregate minor certificate](../results/direct_splitting_hook_parent_320_20261116/hook429_active_rank_forced_overlap_v1.json), SHA `979f2bb306606be9af6e8bbcd7f8eb7c20445718d3e642a81202f389c3a86dfc`, selects 126 source columns and 126 target rows across those diagonal blocks. Each block minor is nonzero at both primes. The determinant of the full selected minor has nonzero constant terms **48,882 modulo 65,537** and **464,254,044 modulo 998,244,353**. Off-diagonal wedge entries cannot change that constant-term determinant because the selected matrix is block lower triangular at (s=0). Thus the full hook map has rank at least 126 over the characteristic-zero momentum-function field and at the null special fibre, irrespective of the uncomputed wedge coefficients.

The previously certified old map has generic rank 393 in the 496-dimensional scalar target, and null-fibre rank 387. This gives the weaker full-target bound

\[
\dim(\operatorname{im}M_{\rm old}\cap\operatorname{im}M_{429})
\ge 393+126-496=23
\]

generically, and at least (387+126-496=17) at (s=0).

The stronger bound uses the support restriction. Sources of radical degree at most six have **132 old columns** and **171 hook columns**. Their images lie entirely in target degrees at most seven, a **220-dimensional** target. The same certificate supplies nonzero 132-square old minors at (s=0,1) over each of two primes, proving that the old low-degree map is injective both at the null special fibre and generically. Hence, in that common 220-dimensional target,

\[
\dim(\operatorname{im}M_{\rm old}^{\le6}\cap
\operatorname{im}M_{429}^{\le6})\ge132+126-220=38.
\]

This holds generically and at (s=0). Generic injectivity makes the old-source projection of each mixed relation nonzero. Clearing rational denominators produces a polynomial relation in the specified enlarged parent. The bound on the null-fibre intersection alone would not prove that a chosen generic relation has a nonzero old component after specialization. The separate explicit relation does have that property.

## Next decision

The [degree-zero through degree-two exact join](direct-splitting-hook429-degree02-polynomial-identities-20261116.md) now supplies five independent polynomial mixed identities with sources of degree at most one in `s`. Its 50-by-47 null block has rank 42; stacking the first-order block leaves rank 45 and two constant-source identities. All five null directions lift; the saved polynomial basis has first-order correction supports 0, 2, 2, 3, 3. The exact generic rank of this restricted map is 42. The earlier pointwise null `Fhat(0)L330` zero is structural for every scalar source in this fixed physical-factor category and cannot distinguish the five identities. A later complete gamma-block and parity audit proves their specified `Fhat L330` scalar image is identically zero. Old source conditions remain separate for future positive candidates. Incoming odd-16/gauge descent remains separate. A positive projected mixed relation is not an irreducible off-shell 11D supergravity multiplet and does not yet extend the Einstein field equations.
