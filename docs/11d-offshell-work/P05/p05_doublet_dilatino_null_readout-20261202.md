# P05: the frozen dilatino/gaugino rows do not factor through old null fermions

The [positive pure-form forward test](p05_doublet_dilatino_vector_candidate-20261202.md) does not imply that these spinors can be identified with existing fermions. At the reference nonzero null \(p=(1,1,0,\ldots,0)\) with zero tilt, all frozen native responses solve the Dirac equation, but no common on-wave linear readout from the actual old fermion gauge quotient reproduces them.

## Exact common-readout test

Let \(V_B,V_F\) denote the literal old Euler kernels modulo the actual gauges. The recorded gauge ranks are 14 on bosons and 8 on fermions. Both resulting wave spaces have dimension 32. The transverse tensor representatives used for \(V_B\) are checked to be in the Euler kernel, in the temporal section, and to span the full wave space; the 22 pure-form representatives are a subset.

On \(\mathbf C^8\otimes V_B\), let \(H\) be the horizontal concatenation of the eight old boson-to-fermion arrows followed by fermion gauge reduction, and let \(A\) be the matching stack of frozen [Nishino–Rajpoot dilatino/gaugino](https://arxiv.org/pdf/hep-th/0011066v2) rows with the previously fixed dictionary. The checker verifies that the old raw arrows land in the literal old Euler kernel and that the native arrows annihilate the actual boson gauge. The 32-component native Dirac symbol \(D_N\) has rank 16 at this null. Every column of \(A\) lies in \(\ker D_N\).

A single linear map \(L:V_F\to\ker D_N\) satisfies all eight equations \(L H_i=A_i\) precisely when \(\ker H\subseteq\ker A\). Over \(\mathbf Q(i)\) the actual tests give:

| Input and old-output convention | Rank of old stack | Rank of native stack | Rank after stacking both | Rank of native stack on old relations |
| --- | ---: | ---: | ---: | ---: |
| All 32 waves, old gauge quotient | 32 | 16 | 48 | 16 |
| 22 pure-form waves, old gauge quotient | 32 | 16 | 44 | 12 |
| All 32 waves, old responses before fermion gauge reduction | 40 | 16 | 56 | 16 |
| 22 pure-form waves, old responses before fermion gauge reduction | 40 | 16 | 48 | 8 |

On the full old quotient, \(A(\ker H)=\ker D_N\), not just a nonzero subspace. Consequently even a linear projection of the frozen native outputs must vanish on their entire Dirac wave space if it is to factor through \(H\). Nor can adding any common old-output term to \(A\) change these defects. These statements concern the frozen variations with old arrows and quotient unchanged; they do not exclude a different gauge resolution, a different spine of transformations, or other native kinetic mechanisms.

## Literal pure-form relation

Use the pinned zero-based charge labels and let \(z_1=e_5+i e_6\), \(X_{ar}=e_a\wedge e_r\wedge z_1\), in ordinary old three-form coordinates. These are transverse solutions at this momentum. The test vector is
\[
 v=Q_0\otimes(X_{37}+iX_{38}-iX_{47}-X_{48})
       -2iQ_3\otimes X_{37}.
\]
The full old **raw** signed fermion response is zero on \(v\), even before reducing modulo gauge. The frozen new response has just two nonzero entries: row 3 is \(-2i\) and row 11 is \(2\), in the pinned 32-row order. The native Dirac symbol annihilates this nonzero response. Thus the mismatch is between actual on-wave responses, not a spurious off-shell target component or an old pure-gauge convention. The receipt also records a separate mixed relation whose old raw response is nonzero but exactly an actual old gauge image.

The reference fibre already fails, so no rotated holdout or locality claim is called for. No propagating action was appended. This test is separate from the pure-time 44-input forward-arrow test.

[Checker](../../../scripts/offshell11/p05_doublet_dilatino_null_readout.py) and [exact receipt](p05_doublet_dilatino_null_readout-20261202.json). Receipt SHA-256: 56e3b06c162fe341a38f4e7f2e1b61ec845551599cf17f087e6f01c143f7acf0 (byte-identical local replay).
