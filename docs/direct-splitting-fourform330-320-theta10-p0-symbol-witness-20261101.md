# Strict fourform 330: scalar-positive degree-ten symbol

## Scoped result

At zero momentum in the fixed split frame, there is an explicit Spin(9)-invariant source
\(A_{10}\in\Lambda^4V\otimes\Lambda^{10}S\) for which
\[
P_{320}\partial_\theta A_{10}=0,\qquad L_{330}A_{10}\ne0.
\]
Here \(P_{320}\) is the gamma-traceless vector-spinor projection of the first \(D\) derivative. This is a **leading-symbol witness only**. Its nonzero-momentum lift, strict \(C_\sigma\) membership, intrinsic \(\widehat F\) scalar valuation, incoming odd-16 channels, and physical quotient are unproved.

## Exact construction and complete zero check

The [full invariant-matrix receipt](../results/direct_splitting_fourform330_d1_20261031/theta10_full_symbol_rank.json), SHA `2d62c07897018a36d67659289961ffde0528835a454a4d935adef03b20d6a16c`, contains all 650 invariant source channels and 660 complex invariant target channels. Exact rational rank is 597; adding the radical-zero scalar functional raises it to 598. Its 19-term scalar-normalized kernel vector is supported only in radical degrees 0, 1, and 2. The [independent exact matrix audit](../results/direct_splitting_fourform330_d1_20261031/theta10_full_symbol_independent_audit.json), SHA `09d72fe1669d32f2c1643e523b9adabad8d59a1dc5fefb481c56ec34bfcd0d48`, reassembles all 650 columns, verifies the zero relation and a mutation. Highest-weight source construction plus the corrected \(RJ\) spinor transport make the physical source Spin(9)-invariant.

The independent [physical-source ABI audit](../results/direct_splitting_fourform330_d1_20261031/theta10_19term_source_abi_independent_audit.json), SHA `cc6fa6c6ffa77ca4ed4c16a8a758c3eb9405b9788b382f0da2a500bc44ce647a`, reconstructs and byte-compares every one of 37,414,272 physical source records, including Hodge-paired external coevaluation and \(RJ\) transport. The four groups have 35,904; 309,632; 1,794,304; and 35,274,432 records. The integer physical source is four times the primitive abstract coefficient vector.

The [exact full-output validator](../results/direct_splitting_fourform330_d1_20261031/theta10_19term_gpu_output_validate.json), SHA `b643bf4d5d290488c00c34f3639d66e8140f568c5adcd8a60ec28c9a60fcd635`, checks all 104,896, 1,655,808, and 9,683,520 sorted target keys in radical grades 0, 1, and 2. **Every value is zero.** Other target radical grades vanish structurally because the source uses only \(k=0,1,2\) and \(\partial_\theta\) maps \(k\) to \(k\) or \(k-1\). The CUDA action table has SHA `a4f8dd7342b1bf74719d151e80c466deb819971bec2492aae3616200d8460240`, matching the independently checked degree-eight projected-action ABI. The [independent binary audit](../results/direct_splitting_fourform330_d1_20261031/theta10_19term_gpu_independent_audit.json), SHA `4fcd12ba9bc88f5afd3ebdba086a9d26d6fb73d5e336aadf576cef5574db43c5`, parses every input and output record, checks the projected-action coefficient bound, and confirms all-zero outputs. A separate [CPU selected-key replay](../results/direct_splitting_fourform330_d1_20261031/theta10_19term_gpu_selected_cpu_check.json), SHA `7abd153f7710451f994da7999c01d3b9eabd34da6b32b9390f47d85d1cf70b8f`, scans original physical records for three grade-one and three grade-two keys and reproduces zero, including a nonzero first-record mutation.

The [reproducible CUDA runner](../scripts/offshell11/theta10_19term_gpu_runner.sh), SHA `c8c8083c3bcac48f610fe1a349aafe0dc0fce5ef5a0a61a1c8493126dca233e6`, validates a SHA manifest on the remote host, then runs normal, replay, different block sizes, reversed input-file order, and first-record mutations. All normal modes have byte-identical sorted raw-output hashes. Deterministic `gzip -n` compression also reproduces all three compressed hashes. Mutations give 110, 99, and 88 nonzero keys. The [preflight](../results/direct_splitting_fourform330_d1_20261031/theta10_19term_gpu_preflight.json), SHA `0a4ba4bde252503253b4a67a0ad8fa51026099a94e11c00a7b95344c415455c8`, bounds **absolute per-key atomic sums**, in all thread orders, by at most \(9.903\times10^{16}<2^{63}\). Prefix memcheck, synccheck, and racecheck report zero errors; they are not full-run sanitizer proofs. The runner's `sync` flag changes logging only, since every batch synchronizes. The [combined physical binder](../results/direct_splitting_fourform330_d1_20261031/theta10_19term_p0_physical_binder.json), SHA `bf05045c9b90a9e04aee91d4a61385f9a2d1bb1e2edbc36e5f965247865434b2`, checks the current receipt chain.

Finally, direct full-source \(L_{330}\) contraction gives radical-zero scalar \(95{,}800{,}320\ne0\). The [independent scalar audit](../results/direct_splitting_fourform330_d1_20261031/theta10_19term_scalar_physical_independent_audit.json), SHA `776056add7d310eb001b5f39313221032fb78e1aa946d669728d8084473dece0`, recomputes it from every physical record and checks a mutation. This equals four times the abstract normalization denominator \(23{,}950{,}080\), so the invariant matrix and direct physical scalar agree.

## Next gate

A regular first momentum lift requires a degree-twelve correction \(A_{12}\) satisfying
\[
P_{320}\partial_\theta A_{12}=-P_{320}(C\!\not p\,\theta)A_{10}
\]
at theta degree eleven. The [bounded character/support preflight](../results/direct_splitting_fourform330_d1_20261031/theta12_lift_preflight.json), SHA `076b40140fd9967d5a607bff15098fcf1d7b30aa3be191e357e20937cebe1279`, counts 1,065 invariant source channels and 1,200 target singlets. The displayed source has radical grades 0 to 2, so a necessary first screen uses 120 correction channels in grades 0 to 3 against 80 target singlets in grades 0 to 2. This is only a support bound: full equality must also control off-support spill.
