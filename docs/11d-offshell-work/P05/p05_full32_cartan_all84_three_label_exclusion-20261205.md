> **Correction: physical interpretation withdrawn.** The archived arithmetic is reproducible, but its mixed Casimir operator had a reversed product. This result does not decide the intended field or wave test. See the [operator correction](p05_full32_cartan_mixed_order_correction-20261205.md).

# All 84 distinct three-label candidates fail on the pinned model

On the same 126 distinct literal equations with 125 correction coefficients, all 28 triples containing 85 and all 56 triples omitting 85 have nonzero augmented determinant modulo 65521. All input denominators are units at this prime. Thus each augmented rank is exactly 126 over the rationals; the 125 coefficient columns have rank 125. No choice of correction solves any of these systems. The two lists are disjoint and exhaust the choices of three distinct labels among the nine allowed labels.

For the 56 new tests the identity response is included on the physical target as well as the correction coefficients. The 20 positive-order equations on their own have full row rank and do not yield the obstruction. The two independently assembled operator bases agree on each full determinant. Both the 28-case and the 56-case outputs were reproduced byte for byte in a fresh directory.

Scope: embedded wave lifts in the original pinned plus-sector homogeneous correction domain with both pole tails. Smaller embedded packets would lie in a tested triple. This does not identify an irreducible subquotient, rule out the four-label candidate, or establish descent away from the pinned trait.

[Standalone replay bundle](p05_full32_cartan_all84_three_label_exclusion-20261205.tar.gz), SHA-256 `a27d02c868090279244e85062b742709c7f4ec776ac3298d0000cf7efd4e0bfe`. Extract to an empty directory and move the archived screen56.json aside before running `python3 screen56.py` (the checker uses exclusive creation); run `python3 all28.py . replay28.json` for the complementary family. Compare the outputs to the archived files. [Earlier 28-case result](p05_full32_cartan_all28_fixed85_cubics_excluded-20261205.md).
