# Streamed continuation of the full-residual N[3,1] contraction

This is the single bounded continuation of the [N[3,1] preflight](p05_full32_nonminimal_metric_mixed_t6h2-20261203.md), not a replay of that monolithic preflight or of the earlier mixed coefficients.

The folded spin bra is generated once into a saved file and verified against the input digest, term count, and merge statistics from the preflight. The signed \(Tq_0\) reads are spilled in sorted runs. The merge keeps complete \((\theta\text{ word},\text{spectator})\) groups together, applies the active harmonic projector \(H_4\) to each group, and emits a bounded modular request dictionary. Request spills retain their input group ranges and hashes. A second external modular merge collates the full \((\theta,\lambda)\) keys, so the shared cofactor evaluator sees each surviving request once. The global raw-top, harmonic-top and distinct-request counts are checked against the monolithic preflight without materializing its dictionaries.

A small independent subset compares the entire streamed request dictionary to the direct harmonic-top method. The external merge emits strictly increasing keys. The native sparse cofactor evaluator uses a bounded shared cache, signed integer products and exact reductions. It is cross-checked on twelve separated requests against the integer reference circuit. Each checkpoint binds the request stream hash, a contiguous half-open range, its endpoint keys, the modular partial sum, and the cumulative sum; the checker verifies range coverage and both endpoint keys against the actual merged file.

The completed stream contains **4,023,456** unique requests from 127,294 complete harmonic groups. Its 32 request spills have at most 319,988 distinct keys each. The 41 cofactor ranges cover \([0,4023456)\) exactly once. Recombining their stored modular sums independently gives the raw residue \(23404\).

In the finite-comparison normalization, **\(N[3,1]=55670\bmod65521\)**, with \(N[1,3]\) supplied by symmetry. The switch-rule partial sum is now **\(30227\bmod65521\)**, with four coefficients still missing. The single streamed run took 193.60 seconds elapsed with maximum RSS 364,871,680 bytes. It stayed within the live-request cap and did not require a second bra regeneration.

The exact live request cap is 450,000 distinct keys. No additional coefficient, larger-cap run or expensive prior replay was started. The stream checkpoints are local in the saved work directory.

[Receipt](p05_full32_nonminimal_metric_n31_stream-20261203.json). Checker: p05_full32_nonminimal_metric_n31_stream.py with p05_full32_nonminimal_metric_stream_cofactor.cpp.
