# Forward and transpose controls

The forward calculation scatters the archived seed through tangent and right-action matrices, then changes all masks into two oscillator indices in eight passes. The audit fixes each output word and matrix-unit row, solves for the unique possible spectator and expands each input oscillator coefficient directly as a sum of native words scaled by 256. It contracts these words against one-body predecessor stencils, memoizing repeated requests, and removes the factor 256 once. Root-vector expansion is separate. The implementations share upstream tables, source tensors and seed, not the evaluated bank.

The reverse minor selector uses zero-based serialized row indices. All 1444 entries agree. Dropping the signed second axis changes 384 entries. Duplicating a row kills both determinants. The 17724 distinct stencils have 228046 merged terms and the audit uses 179732 mask visits. Both primes use the same integer source tensors.

The source check verifies 40960 oscillator commutators. An initial diagnostic included the scalar part of a nonorthogonal Cartan Clifford product in the expected label action. A commutator ignores this scalar. The diagnostic now uses the bivector only; no source or physical entries changed.

Use ./check.sh to check manifests and the integer source. Explicit ./check.sh replay also reproduces the decision and independent audit. No preliminary screen is needed.
