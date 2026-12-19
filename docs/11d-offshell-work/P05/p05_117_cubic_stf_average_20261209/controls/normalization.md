# Third cubic STF: independent normalization and join

The pinned third-khat.tsv has 81 distinct nonnull nodes and 10,344 nonzero four-mask entries. Each bank row is already a rational coefficient with denominator 1024. In exterior grade four the trace dual of a signed wedge uses the reverse-bit complementary-label mask (not its Boolean complement); the sign is the product of its four h labels. Both reversing the four labels and reversing a four-letter Clifford product have sign (−1)^6=+1. The bank's fixed H/reversal occurs twice in the dual pairing and does not change this norm. On each node the checker evaluates the signed trace contraction divided by 1024² and q(v)², yielding **tr(K²)/256=7** identically. This is the norm of K, not Khat=qK.

Independent Casimir check in the same C8 normalization: the 44 splits into dimensions 35/8/1 with eigenvalues 16/7/0, the 84 into 56/28 with 15/12, and the 128 into two 56 and two 8 with 15/7. The weighted average is 14; the weighted squared differences total 728+168+896=1792, giving 7. This uses ordinary left trace, not supertrace, and includes all parities.

## Contract and combinatorial weights

The join accepts an optional second TSV of exactly 81 records `i j t p` (tabs, no header), with p canonical mod 65521. Its contract: p already includes `third-khat numerator / 1024`, both signed spectators, and all coefficient and shuffle weights, but excludes the four common left-rail denominators and the physical-radius pull factor. If the producer already applies either of the last two factors, adjust the explicit join contract rather than apply it twice.

On the sphere the pull of four F_v factors supplies q², but K=Khat/q, so the net carry of the stored bank is q. The four common left factors contribute 2^−4=1/16 in addition; their four parity crossings contribute +1. Thus for q_phys=−2, normalized trace against K is −mean(p)/8 and **b₃=−mean(p)/56**. The ratio uses the fixed radius only after the homogeneous extension; replacing q_phys by q of each probe gives the wrong polynomial and is not the join. If p is supplied in numerator rather than bank-rational units, divide by 1024 first, once. At the calibrated entry the one-edge coefficient is −2b₃ and the paired reciprocal one is −4b₃ under the sealed same-section transport convention.

For theta length l, use the coefficient of exp(xD+yU) as the sum of all ordered words with the prescribed down/up counts divided by l!. A shuffle form may instead use the normalized average over all binom(l,d) interleavings times 1/(d!u!), but a single ordered product times 1/(d!u!) is not an interchangeable formula. Enumerating the positions of the four marked left factors inside these words already accounts for their shuffles. Do not multiply by an additional binomial or 4! when using this word sum and the antisymmetric bank. If direct commuting even raw-slot replacements are instead enumerated exactly once, their disjoint permutations cancel the corresponding exponential factorial; this is not a second division. Lambda coefficients from a Taylor arc are already divided powers. If taking raw commuting derivatives explicitly, apply 1/(a!b!) once for a down and b up lambda replacements. Each right-only theta spectator has its own 1/2 and signed canonical reordering; lambda spectators do not carry that theta factor. A physical upper/lower sign already spent in canonicalizing the theta rail is not inserted a second time; a raw lambda y coefficient needs the geometric up sign. The integer join does not certify that an unknown future producer adhered to these conventions.

## Signed 81-grid reduction

For v=e_i±2e_j (t=±2), with B_i=p(e_i),
$$
 C_{ij}=[p(e_i+2e_j)+p(e_i-2e_j)-2B_i-32B_j]/8.
$$
The odd mixed monomials cancel, and the coefficient of x_i²x_j² has factor 4 in each summand. Mean is (4/99)[3ΣB_i/q_i²+ΣC_ij/(q_iq_j)]. No square roots, no probe radius division, and all this uses the actual inverse metric of q=(1,−2,+2,−2,+2,−2,+2,−2,+2). The planted quartic gives 33/99 and detects absolute-metric weights, omission of mixed terms and duplicating the plus probe in place of the minus probe. No seed value was read.

## Scalar cubic backup if b₃ vanishes

A zero b₃ would clear just the trace-free cubic diagnostic. Absolute scalar a₃ requires a distinct ordinary trace (without K), retaining grades that contract to scalar, and a homogeneous sextic moment rather than this quartic bank. The metric Wick mean of a sextic uses coefficients indexed by 6, 4+2, and 2+2+2, with relative factors 15, 3, and 1 and common factor (−2)³/(9·11·13); divide each monomial by the corresponding product of q_i powers. A sparse inverse-metric derivative contraction is preferable to a dense three-axis grid if the evaluator exports the necessary coefficients. The existing lower scalar coefficients imply opposite-product cubic scalar 2a₃+837 with no independently introduced order-three Gram term; a beta cubic continuation would have to match it in the same pairing frame. No scalar, b₃, or physical seed coefficients were evaluated in this audit.

Rebuild: rustc --edition=2021 -O check.rs -o check; ./check THIRD_KHAT_TSV [NODE_TSV].
