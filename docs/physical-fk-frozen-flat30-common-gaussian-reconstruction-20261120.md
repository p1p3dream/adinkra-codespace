# Common Gaussian reconstruction for the PBW30 degree-three lift

The 23,595-dimensional family has a fixed source normalization for
characteristic-zero reconstruction. The two complete field lifts at
257 and 269 remain valid. The added checks identify the same candidate
over different fields rather than independently choosing a different
point in each affine solution space.

## Fixed square and conjugate embeddings

The literal degree-22 prefix has 183,909 rows, 543 source columns,
and rank 417 in the two original fields. GPU elimination of the
coefficient matrix selected 417 independent columns. Elimination
of the transpose selected 417 independent rows. The other source
variables are set to zero. The root kernels use the same 411 frame
and four scale identity coordinates across the tested fields.

At 257 and 269, both embeddings of the Gaussian unit have now been
run on the same fixed square. Every reconstructed field vector
satisfies all 183,909 equations of the prefix in its own embedding.
A separate full-layout field witness was already verified for each
of these primes. Averaging and differencing the conjugate answers
yields modular real and imaginary coordinates in a common basis.

The wider 16,381-prime test repeats the root extraction against all
727,628 original frame equations. Bounded FP64 dot products and
64-bit sketch accumulation keep the larger-prime arithmetic exact.
The fixed 417-row literal square is nonsingular in both embeddings
at this prime. The wide selected replay is not a new full-layout
verification.

## Reconstruction and acceptance gate

The held-out trial used residues with a 114-bit CRT product and did
not reconstruct a lift. Of 360,708 real and imaginary weighted
source entries, 52,302 did not reconstruct at the symmetric bound;
77,726 of the comparable entries disagreed with the held-out
prime. This is insufficient reconstruction precision, not an
obstruction. A detached 16-prime batch generates more congruences
on the same square while verifying each root basis in its field.
A later held-out trial at 156 bits also failed: 52,048 entries did
not reconstruct and 77,974 comparable entries disagreed with
the held-out prime. The archive preserves both trials.

The characteristic-zero acceptance gate is independent of the
reconstruction guess. It first substitutes the rational candidate
into the original signed simple-root equations, checking every
integer residual after clearing its denominator. A second verifier
regenerates the literal route plan and uses an explicit integer
bound on every cleared three-form or metric coefficient. Only
after both embeddings verify at enough new primes that their
product exceeds twice that bound can it certify zero literal
residuals. The omitted low bands are checked separately by the
typed frame and scale PBW-degree bounds.

No rational candidate or characteristic-zero lift is claimed as
of this trial. Nothing here constructs an independent off-shell K.

[Common pivots, paired residues, and held-out trial](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-flat30-common-gaussian-reconstruction-20261120/).

## Measured residue throughput

The first sixteen added fields all sealed and took approximately 26
seconds each. A reusable signed Gaussian operator now caches the 133
metric and 284 three-form pivot rows. Its integer reconstruction uses
an explicit coefficient bound. On an independent literal replay, all
417 by 543 field entries match. The first new field at 15,661 used
both the cached and original route paths from the same authenticated
source: both conjugates give identical coefficients and weighted
vectors. The cached evaluations and solves took 3.08 seconds combined,
versus 7.20 seconds on the original path, excluding the 0.60-second
legacy staging step and the one-time cache build.

The 32-field batch uses the cached operator and checks phase inference
against an actual conjugate solve on the first and every fourth field
thereafter. The phase mask was initially tested on ten independent
paired fields. These checks are not a proof of the phase structure in
arbitrary characteristic. The first routine fields took 18.6 to 22.3
seconds, down from approximately 26 seconds in the original batch.
The new batch has not replaced or interrupted the canonical cubic job.

A same-input H25 test at 16,381 evaluated three host-to-GPU handoffs.
Leaving 12,000 columns for CUDA took 12.27 and 13.31 seconds. Leaving
15,000 took 13.17 seconds before the extra check of a different pivot
normalization; leaving 10,000 took 14.14 seconds. All recover the same
full kernel span and pass original-equation checks. Thus no larger
handoff is justified by these concurrent-device samples. In the
routine residue batch, the main host costs were roughly 7.5 seconds
for sparse pivoting, 3.5 seconds compiling field-specific executables,
and 3 seconds staging the merged source. A matched four-leg test found
that writing and rereading the transient source uncompressed takes
0.52 to 0.53 seconds instead of 3.54 to 3.56, with matching array
hashes. The uncompressed option is available for the next run; the
active batch was not restarted. The device's busiest math, not the
remaining CPU and setup work, should be compared separately.

The larger reconstruction test reached 296 bits and tried 47
shared-denominator candidates. None passed two independently paired,
held-out fields. This is not a characteristic-zero nonexistence result.

[Timing, cache, and held-out receipts](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-flat30-residue-acceleration-20261120/).

## Direct check of the second embedding

The follow-on batch retains periodic full independent conjugate
solves, and checks every remaining inferred conjugate directly:
transport from the fixed source coefficients must reproduce all
180,354 weighted coordinates, then all 417 pivot rows must have
exactly their required values. Packed input transfer keeps this
check on the GPU without re-solving the square. On the independent
16,381 fixture it matched the old and new full solves, rejected
two mutations that leave the positive embedding unchanged, and
took 0.28 to 0.37 seconds versus 0.82 to 0.88 seconds for the full
second solve. A failed inferred check falls back to a full conjugate
solve. Direct substitution proves the second candidate satisfies the
chosen field equations; it does not claim uniqueness in that
embedding, full-layout coverage, or characteristic-zero lifting.

The subsequent 504-bit reconstruction trial tested 63 candidate
denominators. None passed the coefficient test at three independently
paired held-out fields. The 48-field continuation is queued behind
terminal success of the active 32-field tranche to avoid GPU contention.

The 32-field tranche finished with no skipped or failed fields.
The next tranche started without interrupting the canonical worker.
Its first routine fields took 17.25 to 17.40 seconds, down from
roughly 26 seconds per field on the original path, even with the
extra exact conjugate substitution. In those fields it checked the
second embedding in 0.25 to 0.31 seconds. The scratch merge took
about 0.45 seconds, without changing the source coordinates.

The 712-bit shared-denominator trial produced no candidate matching
the four independently paired held-out fields. Separately, paired
fields alone give a 337-bit CRT product and a rigorous bounded-height
exclusion: there is no vector in this fixed normalization matching
these reductions with every reduced numerator and denominator at
most the recorded 168-bit bound. This is a height restriction on
the selected rational normalization, not an obstruction to rational
lifting or to a different pivot choice.
