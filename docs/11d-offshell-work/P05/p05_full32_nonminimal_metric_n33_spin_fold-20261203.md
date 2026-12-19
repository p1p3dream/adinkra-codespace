# N[3,3]: Signed Spin(9) reduction of the sealed B polynomial

The 42 extra signed monomial lifts are products of two commuting quarter-turn spin factors from disjoint transverse coordinate pairs. In the literal Clifford frame each has the form `(I+GiGj)(I+GkGl)/2`, preserves both spin halves and the charge pairing, and commutes with the two longitudinal gamma matrices. The eight old folding generators are included, not replaced. The extra lifts alone generate 10,752 underlying permutations. Including the old relations gives 21,504 underlying permutations on all slots and a rank-five diagonal sign kernel, or 688,128 signed elements. The closure computes the kernel from Schreier loops and checks conjugation stability.

The relation is a signed coinvariant relation, not an orbit average. A lift contributes its sign on all three symmetric lambda slots, all eight exterior theta slots, and the spectator. Only theta reordering contributes an additional inversion sign. For a diagonal kernel mask the sign is the parity of occupied slots with multiplicity. A diagonal or residual theta stabilizer of sign minus one kills the term, since 2 is a unit. Otherwise the least key receives the transported coefficient once. Both literal pair tables commute with all 50 signed lifts, checked on 921,600 entries. The ordinary terminal functional preserves the signed relations by Spin(9) invariance; the integer reference contraction of a nonzero selected extremal key gives 24099 modulo 65521, unchanged under all 42 extra lifts with their signs.

The checker first fixes the spectator and lambda multiset with a precomputed transporter. It then searches only that top state's theta stabilizer. Independent full-orbit checks on 45 terms verify the chain and all old and new generator relations, including sign. Fifteen disjoint top-key buckets keep the fold bounded. The largest folded live bucket is 71,827 keys. No old A1 output is reused.

The complete sealed B polynomial refolds from 5,773,759 to **601,832** nonzero signed keys; 118,648 input records are killed by negative residual stabilizers. On the canonical output the original ordinary A1 reach 4 costs exactly **276,232,293 pair words**, below the 2.5-billion cap. The measurement is for A1 only, not a terminal scalar or a bound on A2.

## Bounded ordinary continuation

A two-input angular power control agrees term for term with direct full-orbit reduction. The single reduced run then processed all 601,832 B keys and the predicted 276,232,293 A1 pair words. It measured 2,170,568 final A1 keys and **440,731,890** exact A2 pair words on that output. Both A1 and the A2 forecast fit the work guard.

The complete packed A1 checkpoint would require **26,046,816 bytes** against **7,000,183 bytes** available while retaining the original files and the new folded B checkpoint and group table. The run stopped before writing that checkpoint. A2 and cofactors did not start, and there is no N[3,3] scalar. The direct A1 manifest remained unchanged. The bounded continuation took 71.70 seconds with maximum resident set size 219,545,600 bytes.

The next engineering step would be keeping the angular powers resident and fusing the stage handoff, with a hard memory bound and a separate terminal byte check. The measured A2 words do not certify A3 or the cofactor stream. No fused run was launched.

[Bounded-run receipt](p05_full32_nonminimal_metric_n33_spin_run-20261203.json).

[Fold receipt](p05_full32_nonminimal_metric_n33_spin_fold-20261203.json). The signed fold and reduced power checks are in `p05_full32_nonminimal_metric_n33_spin_fold.py`, `p05_full32_nonminimal_metric_n33_spin_fold.cpp`, and `p05_full32_nonminimal_metric_n33_spin_power.cpp`.
