# Retained row 7: physical pole response for the fifteenth column

**Accepted:** b₇ = 54409 modulo 65521 at (1,3,252,65215), ell order −2. This is a raw column-15 response on one previously retained row. It neither increases the verified rank of 14 nor decides irreducibility. No site 1401 work was performed.

## Audit

- A single release Rust terminal ran on stonkbot using the authenticated physical seed and frozen [64,962-key stencil](../row7-terminal-preparation/receipt.json). It matched all 912 archived anchor values before evaluating the target. The [production receipt](receipt.json) seals 226 passes, 511,852 native mask slots, and 2,047,408 charged visits; 73,440 was the maximum in one pass. Elapsed terminal time was 674 ms, not total preparation time.
- A [separate verifier](independent-audit.log) checked every pass link, sector, key, signed weight and contribution. All 3,444 table entries on the two independently available archive masks matched, including their zeros. This is an audit of the actual run, not a second full physical read.
- [Separate stream reconstruction](root-acceptance.json): unscaled straight A = 36491 and migrated-center B = 41672. The frozen coefficients give (59568 A + 30327 B) mod 65521 = **54409**. No additional factor is applied.

## Reduction

The [ingestion record](ingestion.json) preserves b₇ without assigning β₇ or inventing earlier reads. Multiplying the known inverse-triangular row by the archived response matrix gives the seventh coordinate functional (zero-based). The known constant in the expression for β₇ is 59610; its other seven terms still depend on b₀ through b₆. The first missing datum in triangular order is b₀.

## Reproduce the read-only checks

Extract sealed-output.tar.gz in private scratch for terms.json, sector masks, all 226 pass records and their receipts. The sibling row7-ward and row7-terminal-preparation packages contain the unscaled straight and migrated covectors. Decompress archive-control/expected.json.gz. Build the Rust binaries in review/ offline and run verify-values with paths to the straight, center, archived expected values, and produced terms, followed by the terms digest from receipt.json, the proposed scalar, and a new output path. The ingest binary takes ingestion-template.json and the stream verification output. No physical evaluation is required. Source and frozen seed/anchor input archives are also preserved.
