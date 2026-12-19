# Completed projected read of the archived raw metric input

**Source correction.** The [separating chart and closure counterexample](p05_full32_metric_top_chart-20261203.md) show that the archived input does not represent the claimed closed residual. The arithmetic below is unchanged. Write `r_raw` for the input actually contracted.

In finite-comparison normalization the selected functional on that input evaluates to
\(\ell(D P D^*r_{\rm raw})=62256\pmod{65521}\), where \(D=Tq_0\) on the global B8 primitive and \(P\) selects the allowed types. All ten switch coefficients are present. The last orthogonal coefficient is 59714; it contributes 21077 to the preceding sum 41179. The denominator and transfer factors used here are units at the reporting prime. Nonvanishing thus rules out an identically zero rational read. The residue is not an exact rational value.

The [two-path source receipt](p05_full32_metric_closed_source-20261203.md) identifies the omitted spinor-ghost contribution. The corrected residual is now known; the ten archived switch reads do not evaluate it.

**Cross-check.** The [final receipt](p05_full32_metric_radial_switch_complete-20261203.json) checks the last normalized independent read against the full transfer row. It also recovers every numerator coefficient from the ten reads using exchange, reversal and the band bound. Evaluating the resulting polynomial at the original 28 nodes and applying their projector weights gives the same residue without the ten switch weights. That is a second reconstruction, not an independent contraction of the raw input.

**Scope.** This nonzero read does not establish an overlap for the intended closed metric source, a preimage, or irreducibility. At the chart witness the raw cochain has a nonzero differential and its purported diagonal residual is 29979 modulo 65521. Identify the correct closed source and verify its transport before using any of these coefficients for a physical-source claim.

Replay: `python3 scripts/offshell11/p05_full32_metric_radial_switch_progress.py --through 3,3`. The [N33 verifier receipt](p05_full32_nonminimal_metric_n33_spin_durable-20261203.verify.json) binds the six cofactor ranges and their endpoint coverage.
