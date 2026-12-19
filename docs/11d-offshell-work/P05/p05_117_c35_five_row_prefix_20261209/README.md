# Column 14: a five-row modular cancellation certificate

On the existing retained tests, genuine C35 (recipe 120-C35-2) has audited raw values
8184, 29141, 3357, 5446, 59262, 34628, 46348, 47375 and 43139 at sites 0 through 8, respectively, modulo 65521. Sites and per-site receipt digests are in [prefix.json](prefix.json). A raw site value is not the response of the corrected vector.

Normalize the C35 coefficient to one. With coefficients (31943, 5771, 16794, 46721, 18366) on the first five old columns and zero on the other eight, the combination vanishes on sites 0 through 4.

Two arithmetic checks:
1. The archived first-four minor is 51242. Cramer's rule cancels the first four rows. At site 4 the matching lower contribution is 33811, so the residual is (59262 + 33811) mod 65521 = 27552. Subtracting 47155 times the certified fifth pivot (value 53340) clears this residual. [Observation-based elimination certificate](join.json).
2. Solving four earlier measured lower responses directly gives the first four old site-4 entries. Adding the fifth via its pivot gives (17387, 16640, 28532, 44193, 16764). Direct substitution independently returns five zeros. [Cross-check](crosscheck.json).

At site 5 the lower response is not determined by the observations listed in join.json: an explicit change to the row preserves every one of those observations but changes the candidate response by 9201. Its first coordinate is 9900, nonzero in the residue field, so one independently verified unit old210 read is sufficient to decide the next correction. This is a statement about those observations, not about all possible archived evidence.

No new independent functional was tested here. The certified rank lower bound remains 13; no full 13-row cancellation for column 14, rank-14 result, or global irreducibility follows from this checkpoint.

## Eight-row update

All 13 raw C35 scalars are audited. At retained site 7, two separately audited lower-column values, Hodge210 = 51150 and contraction210 = 23261, resolve the needed response. Column 3 was not evaluated there. The lower contribution 47595 plus the raw 47375 is 29449 modulo 65521. Subtracting 25247 times the existing pivot (51124) cancels this eighth row while preserving the seven earlier zeros. The [eight-row receipt](eight-row-update.json) includes the observation certificates and the updated coefficient vector. Rank remains at least 13; this does not prove a fourteenth independent condition.

### Nine retained rows and an independent target functional

The site 8 ticket for D7-120-222 names assembly column 12 (D7 120 triple Hodge). The join bound this particular alias to the immutable ticket, reviewed logical stencil and unit vector before accepting 49216. Earlier signed pure reads were Hodge210=55245, contraction120=55915 and Hodge120=65044. No mixed representative was used for contraction210.

The nine-row ticket (98f6f3e9c9348c4eb157a72c65d0ec97274079d4fcc19184561e87814b2435b4) preserves the previous eight cancellations. On site 8, the raw and lower terms give 43139+44915 = 22533 modulo 65521; subtracting 1891 times the pivot 497 cancels it. The next retained site is 9. See witness14 for the separate rational independence test. Neither result increases the selected rank bound.

### Completed retained panel

**All thirteen retained rows cancel with one normalized column modulo 65521.** The last three mixed measurements used the actual predecessor basis at each step. On sites 10, 11 and 12 the signed lower responses were 19298, 6930 and 21901; the corresponding subtraction multipliers were 63022, 19391 and 9833. The [complete join](thirteen-row-update.json) has SHA-256 b579d22d0c988e40924a7f85bf20e5a5305606790186086a4f3f8889a50e3eb5. It supersedes the partial stopping points above.

A [second Rust verifier](retained-audit/README.md) discarded the join's chosen linear-combination multipliers and checked one final vector on every affine completion of each measured row. Its [result](retained-audit/thirteen-row-audit.json) agrees, including the partially observed rows. This fixes a test vector, **not** rank fourteen. At the independently separated site in witness14 an actual nonzero value s would give minor 61590 × s mod 65521. A zero there would decide only that one site.

### Site 1401: rank fourteen verified

The physical response is 841 and the new minor is 35600 modulo 65521. The [rank-fourteen certificate](../p05_117_rank_fourteen_pole_obstruction_20261209.md) supersedes the pre-measurement rank bound above. For a read-only replay, run from this directory:

```sh
set -eu
(cd site1401 && shasum -a 256 -c SHA256SUMS)
d=$(mktemp -d)
tar xzf site1401/audit-inputs.tar.gz -C "$d"
cargo run --quiet --locked --release --manifest-path retained-audit/Cargo.toml \
  --bin site1401_admit -- "$d" "$PWD" \
  7a41f77046d5bebcd687799a6edc033e7273df6cc6eea342bb9c36d6d579918a \
  88ab541a7fa780252936d189ff1775387078f34b2ae140f1496bcb9fa6787086 \
  "$(shasum -a 256 "$d/admission.json" | cut -d' ' -f1)" > "$d/replayed.json"
cmp "$d/replayed.json" site1401/verified.json
```
