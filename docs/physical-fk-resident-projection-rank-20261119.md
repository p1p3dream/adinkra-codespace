# Exact GPU-resident projection and rank for the frozen literal source

19 November 2026. The Spin(9) highest-weight projector now feeds exact finite-field elimination in the same GPU context. The row-major projected matrix is already the column-major layout of its transpose. Elimination receives that device pointer directly, with no transpose, host download, temporary projected file or device re-upload. Source residue assembly and initial upload are separate and remain unchanged.

The projector still checks all four simple-raising residuals. Elimination can stop at the independently counted highest-weight dimension, since reaching it is an exact rank witness. A deficient input runs to exhaustion and returns its actual lower rank. Tensor products accumulate exactly in FP32 within the verified integer bound and are reduced over \(\mathbb F_{257}\).

## Paired replay on Stonkbot

Both paths used the original grade-25 input and root-plan bytes on the RTX 4090 while the canonical cubic calculation stayed active. The table averages two repeats in standalone, resident, resident, standalone order. Times start with the operands already on the host and include the remote command, both solver stages, and the standalone projected export and checksum. They do not include source staging or upload from the other machine.

| Doubled weight | Input shape | Exact rank | Standalone wall | Resident wall |
|---|---:|---:|---:|---:|
| \((8,2,0,0)\) | \(406\times384\) | 15 | 0.565 s | 0.424 s |
| \((0,0,0,0)\) | \(67{,}744\times512\) | 12 | 2.564 s | 1.984 s |

These two replays saved **25%** and **23%** wall time, respectively. The larger replay avoids moving 69.4 MB of projected residues in each direction. The timed path leaves those bytes on the GPU; a separate audited mode exported them and reproduced both archived projected SHA-256 values exactly.

A duplicated-column input returned exact rank 1 and a zero input rank 0 against a ceiling of 15, agreeing with independent standalone elimination. Memory and synchronization sanitizers both passed on the real 46-transition input. The option is scoped to the highest-weight runner. It does not change the live cubic binary or imply an overall runtime forecast.

The [paired replays and controls](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-highest-resident-rank-20261119/) preserve input and plan hashes, exact export comparisons, binary and source hashes, wall and device timings, and the sanitizer log.

## Shorter host preparation without changing sample bytes

The host now joins radical and Fock labels by weight before enumerating the target coordinates. It selects the same ordered source indices as before but expands radical wedges only for the columns selected. Three actual grade-25, grade-21 and grade-19 controls reproduce the original coordinate order and all 300 chosen source columns. For the grade-19 control with 279,110 target coordinates and 376,356 source candidates, coordinate enumeration dropped from 0.919 to 0.062 seconds and selected-column construction from 1.757 to 0.072 seconds, excluding 0.010 seconds of one-time sampler setup. These are measured host preparation stages, not a total-run forecast.

The compact projection lookup now stores occupied Fock addresses as four-word masks per radical and geometry cluster. For the literal grade-23 weight \((6,2,0,0)\), its allocation drops from 291.0 MB to 16.2 MB. The compact and dense host paths produce byte-identical residues across all 35,102,320 cells and the same root plan. The grade-17 pilot uses this lookup for the larger exterior support.
