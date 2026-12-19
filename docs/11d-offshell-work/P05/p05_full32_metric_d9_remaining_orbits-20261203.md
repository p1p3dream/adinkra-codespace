# Frozen D9 witness: remaining-orbit manifest and first mismatch

The first two previously unchecked signed orbits match the frozen witness. The third fails exactly: its stripped residual is **(-1487i/201600)**, with 240 affected literal rows. An exact quotient kills all eight tested columns, including the entire old kernel, and reads that nonzero residual on the combined source. This excludes the tested span on the frozen blocks plus the new row, not the full (D_9) domain.

## Disjoint manifest and preflight

Use the archived signed (a)-line stabilizer, with no new group or connected-stabilizer computation. For each radical five-set orbit choose its first eligible representative, then partition the active triples by its setwise stabilizer. Keep the signed active members and a signed transporter for each eligible radical set separately. Exclude the forced-zero orbits, the original seeded orbits, and all unforced orbits of the previously fitted complete block. Sort the rest by the stripped representative word.

The manifest contains **791** representatives for **131,544** literal M-free rows with (	heta^5) present. An independent enumeration of its two-level transports checks cardinality and disjointness. Every listed row omits both momentum-support labels, and every stripped radical set omits 5. No covered coefficient was evaluated to make the manifest.

The full source subset schedule and the six factored-column principal derivative schedules have perfect-cache work lower bounds of 768,722,520 and 1,060,812,080 sparse contributions. Their sum of 1,829,534,600 does not include auxiliary plain cofactors, repeated work after cache eviction, or the two cubic exterior transposes. It is not a full-run cap estimate or proof of infeasibility. Use deterministic contiguous batches of twelve representatives, with a durable first-failure checkpoint. The first cubic batch shares the archived 250-node lowering tree and exact right projection; each transpose takes 210,914 moves and 109,782 cached states. The first three source comparisons use 105,806,556 cofactor contributions. No further source reads are needed to decide this frozen witness.

## First failure and the full old kernel

Zero-based manifest entries 0 and 1 match, covering 120 rows. Entry 2 has stripped word
[
 (0,1,2,4,7;,17,24,26).
]
The full first-momentum source is (46i/945), whereas the fixed shared combination reads (4843i/86400). The difference is (-1487i/201600). Reinserting 5 into the ordered word has the common prescription sign (-1), so the unstripped coefficient residual is (+1487i/201600). The sign orbit has 240 rows, all mismatching. The other 788 orbits and 131,184 rows in this manifest were not compared.

Use the seven saved independent stripped pivots, in order ((0,4,12,18,19,23,31)) on the original 39-row block. Let (R_*) denote the new stripped row. The exact functional (R_*-sum b_jR_{p_j}) uses
[
 b=(7i/144,,-79i/72,,7i/48,,7i/48,,7/72,,151i/288,,25i/48).
]
The old kernel is exactly the first coefficient line, since the eight columns have rank seven and the first column is zero on all old rows. Its first new read is also zero. Exact Gaussian substitution verifies the functional on **all eight** columns, not just on the seven pivots. Its source value is (-1487i/201600); allowing any old kernel coefficient cannot change that value. The existing factored no-(	heta^5) zero remains untouched.

No refit, source replay on covered rows, cap increase, earlier top test, or higher-companion test was run. Runtime was 7.73 seconds and measured peak RSS was 1,309,016,064 bytes.

[Exact receipt](p05_full32_metric_d9_remaining_orbits-20261203.json) · [Disjoint manifest](p05_full32_metric_d9_remaining_orbits-20261203-manifest.json.gz) · [Quotient audit](p05_full32_metric_d9_remaining_orbits-20261203-audit.json) · [Checker](../../../scripts/offshell11/p05_full32_metric_d9_remaining_orbits.py).
