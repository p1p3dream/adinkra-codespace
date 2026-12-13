# Retained row 1: 44777 modulo 65521

The single [production run](receipt.json) for column 15 on (2,192,22,65534) at ell order −2 gives **44777**. The [independent verifier](independent-audit.json) checked all 1,487 ordered Ward shards, all 320 merge buckets, both center rails, all 502 terminal passes and the 1,495,602 retained signed terms. It checked 22,622 raw responses against archived values and applied no additional normalization. The [root per-key review](root-term-audit.json) independently recovers 44777 from the saved terms. Canceled terms are absent by construction, not missing reads.

## Prefix admission

The prior row contributes 10549 to row 1. With diagonal 52030 and inverse 37639, the monic coefficient is (44777 − 10549) × 37639 = **33790** modulo 65521. Substituting both monic coefficients (11837,33790) gives (35656,44777); both residuals vanish. See the [root ledger](ingestion.json) and [independent prefix admission](independent/prefix-admission.json). Row 7 remains accepted out of order. This calculation does not raise the rank above 14.

## Audit material

[Input bank](b1-signed-bank.tar.gz), [source receipt](source-receipt.json), [stencil](stencil/receipt.json), [full proof location on stonkbot](proof-location.txt), [verifier](independent/reviewer-source.tar.gz). The signed source has 15,820 nonzero requests, regardless of accumulation order. The raw-first verifier counts 12 additional keys *before* intermediate cancellations; it and the producer agree on every surviving key and weight. In the Ward audit log, the inline-merge completion flag is false because the run used separate out-of-core merge files. The verifier binds the full finish ledger and validates every routed bucket in that mode. No previous physical site was rerun.
