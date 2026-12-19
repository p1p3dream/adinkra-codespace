# Source-basis first-jet coefficient witness, version 2

## Exact scope

Starting from the independently constructed source Clifford matrices and
verified B=T/4, the device constructs gamma words of ranks 1, 2, 3 and 5
and transports them to the component basis. It then evaluates the explicit
BF and six-FB formulas in the first-jet contract against the original
component payload, without an on-shell restriction.

This establishes equality of the stated coefficient formulas in the two
bases. It does not by itself derive those formulas from every printed
spinor-index convention or verify the complete published recursion.
The candidate field phases in the contract remain subject to that audit.

## Corrected implementation error

Version 1 used threepoint::tuple for rank-1 and rank-2 words. That helper
only implements ranks 3, 4 and 5, falling through to rank 5 otherwise.
Both sides of its gamma conjugation check used the same wrong tuple, so
that check passed while the later rank-based lookups were inconsistent.
Its BF and FB residuals are implementation failures, not physics results.

Version 2 uses a general lexicographic binomial unranker. An independent
nested-loop enumeration checks all 1023 tuples of ranks 1 through 5,
including all 330 four-form lookup indices. It also tests transposition
signs and repeated-index zeros in 2024 controls. The old producer, runner,
and failed output are preserved unchanged.

## Result

All 709632 gamma-word entries, 2601984 bosonic-transformation entries, and
28621824 fermionic-first-jet entries agree exactly. The two transformation
families have 19712 and 503360 nonzero coefficient controls. There are no
arithmetic, tuple, gamma-word, BF, or FB mismatches.

Memcheck, synccheck, normal execution and replay all pass and emit identical
payloads. Normal execution took 0.295619 seconds, replay 0.270290 seconds.
The checks operate on integer coefficients, not floating-point fits.
Coefficient construction and comparison are device work; compilation,
input/output, receipt checking and hashing are host work.

Payload SHA256:
84bb712bee6cfb1694a326d75f0df0ca1df362755f5ec9955c2f7cd1da276461

Full source normalization, higher-theta comparison, comparison homotopies,
and constrained scalar-U irreducibility remain open. This is not a new
supergravity theory or a certificate of off-shell closure.
