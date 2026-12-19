# Correction: center transport swaps the lambda bidegree

**Update:** The [corrected baseline](p05_117_corrected_center_baseline_20261208.md) restores both nonvanishing results and the restricted pilot exclusion with new residues. The old values below remain withdrawn.

**Status: center-dependent numerical claims are withdrawn pending corrected certificates.** The total lambda degree is four. Under the geometric center pullback the active and radical lambda blocks exchange, so an output of radical degree r must read a center input of degree 4-r. The sign (-1)^r is unchanged. This applies per term in a stencil, not just to its output label. The former native reopening inherited the same error as the evaluator and was not an independent check of this convention.

Do not use the reported 210 and 120 residues (2436 and 1011), the two shared pole rows, or their claimed 50821 minor to infer nonvanishing, exclusion of the two-/four-column pilot, or a remaining dimension at most 13. The archived files and hashes remain evidence of the old arithmetic. This correction does not imply that either column or the corrected minor vanishes.

Independent diagnostic at the frozen unit reference: read the straight and migrated stencils from ca1484c3 and the seed from 8bc08b2b, aggregate delta powers at 1, and index only the migrated stencil by source (4-f,u,m) rather than (f,u,m). Over F_65521 the straight read is 45980 and the center read changes from 55226 to 52364. The normalized combination (45980-41224*52364)/2 gives 23655. This narrowly tests the indexing correction; it does not independently certify the full highest projection, generic Laurent normalization, or pole rows.

The earlier Cartan primitive proof, exact parity constraints, and the structural reduction to an order-one 15-column regularity test do not rely on these numerical center contractions. No updated physical rank or membership verdict is asserted here.
