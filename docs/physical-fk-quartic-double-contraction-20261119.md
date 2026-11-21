# Exact double-contraction symbol for the vector-source gauge test

19 November 2026. This is the last derivative band of the fixed \(p^2D^{12}\) Weyl ansatz composed on both sides with one-derivative operators. It is not a new family of source coefficients, a production GPU rank result, or a claim about the full physical operator.

## The missing band

For the even source symbol \(A\), the gauge derivative \(D_g\) acts on the right as \(w_g+c_g\). In the established convention with an overall minus sign, the outer \(D_f\) acts on the resulting odd symbol as \(w_f-c_f\). The complete decomposition is
\[
 (w_f-c_f)(w_g+c_g) A
  = w_fw_g A + (w_fc_g-c_fw_g) A - c_fc_g A .
\]
The first two bands are the already implemented \(p^2D^{14}\) and \(p^3D^{12}\) hook response. The inner \(p^3D^{11}\) contraction is part of the latter. The last term is \(p^4D^{10}\). It contracts two distinct original derivative slots of \(A\). The cross-bracket between \(f\) and \(g\) has only one momentum and remains in the cubic band.

If the inner contraction removes \(a\) and the outer removes \(b\), the signed coefficient is the product of the two right-contraction signs with a common minus sign and the two half-brackets. Reversing the pair reverses the removal sign. The compact plan merges the two orientations before application and canonically sorts the added momentum axes. At application it merges them with the original momentum pair: there are **1,001** quartic momentum monomials, not independent split-axis slots. The common denominator for the actual unit-normalized highest hook row is four. The signed integer plan has **6,516** entries, identical at all three primes, and its numerators fit signed 16-bit storage.

## Independent and real-source checks

- An ordered-word normalizer independently verifies all three bands in **200** exact cases, including diagonal contractions and repeated momentum labels. It first antisymmetrizes the source and uses the Clifford exchange and diagonal-square rules on the literal ordered word.
- With the actual primal translation, source gauge and highest \(X_5\) tables, 512 synthetic degree-twelve terms give exact agreement between literal double contraction and the compact plan at all three primes. The [plan canary](../results/fk_eq40_20261031/post-hook-physical-x5-full-joint-77-20261119/quartic-exact-plan-canary-20261119.json) records the coefficient lift and canonical row hashes.
- An independent CPU lowering replay reconstructs all **48,048** production source terms of column zero over its six PBW words, and matches the sealed source transcript and PBW plan hashes. Both quartic implementations agree on every canonical row in all three fields. The [real-column receipt](../results/fk_eq40_20261031/post-hook-physical-x5-full-joint-77-20261119/quartic-exact-column-zero-20261119.json) records nonzero row counts by source degree: \(30,030,\ 30,030,\ 58,058,\ 58,058,\ 72,072,\ 72,072\). In particular the actual vector-seed quartic response is not an identically zero band of this source construction.

There is also an explicit [quartic-only control](../results/fk_eq40_20261031/post-hook-physical-x5-full-joint-77-20261119/quartic-only-G1-control-20261119.json) using the literal vector source seed and the actual highest \(X_5\) readout. It uses source momentum pair \([0,1]\), free spinor 0, and exterior mask 99,327. The outer derivative is 0 and the gauge derivative is 16. Leading and cubic outputs vanish, but the quartic has coefficient 1 at momentum \([0,0,1,2]\) and exterior mask 66,431. This synthetic source is not asserted to be in the 77-column span. It disproves a general identity inferring the quartic formula from vanishing of the first two bands.

## Effect on the pending descent test

If a leading/cubic minor reaches rank 77, no quartic production is needed for the negative answer: additional exact rows cannot reopen a zero kernel. If those bands leave a candidate direction, the quartic band must be checked before it can be declared an actual highest-\(X_5\) survivor. The resident GPU cubic queue is unchanged. Completed groups 19, 18, and 22 removed five unavailable columns from the vector-channel support, leaving 25; they do not increase the verified rank bound of 64. The joint \(G_1,G_2\) lower bound remains 75.

## Resident CUDA verification

The new quartic kernel reads the same immutable GPU-resident terminal states as the leading and cubic kernels. It merges each added momentum pair before hashing, uses the signed 6,516-entry integer plan, and folds all three prime fields in one traversal. The resident ABI supports one to three lanes. Eight accumulation stripes keep a three-lane quartic output below the existing 512 MiB per-band capacity. A checked integer bound forces a fold before any stripe or fold sum can overflow. No expanded source coefficient arrays are uploaded for this contraction. The host still authenticates the source transcript.

The fused three-band column-zero replay agreed with the independent CPU sketch on **576,576 Gaussian residues**. The leading and cubic arrays were unchanged byte for byte. A split quartic replay of ranges \([0,1)\) and \([1,6)\) gives the same entire array. The [GPU pilot receipt](../results/fk_eq40_20261031/post-hook-physical-x5-full-joint-77-20261119/quartic-resident-pilot-20261119/verified.json) pins the plan hash, the original row hashes, and the exact reference. In the combined run the quartic contraction took about 0.40 ms on device; wall time for the small pilot, including setup and source verification, was about 1.88 s. These are pilot timings, not a full-run speed claim.

The [additional device controls](../results/fk_eq40_20261031/post-hook-physical-x5-full-joint-77-20261119/quartic-resident-pilot-20261119/validation-verified.json) check byte-identical memcheck and synccheck runs with zero reported errors, and exact additivity on a two-word range of all three real lanes of group 8. The [three-band rank reader](../scripts/fk/audit_physical_x5_gauge_channels.py) accepts quartic shards only from the sealed plan and only when they match the original leading source identities. It appends quartic rows only on known leading-and-cubic kernel directions; missing entries are never treated as zero. The first whole quartic column is a parity and integration test, not an additional rank increment.
