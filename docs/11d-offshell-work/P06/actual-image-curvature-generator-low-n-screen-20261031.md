# Superseded four-form diagnostic and corrected input variance

**Do not use the scalar-zero receipt in this note as a result.** Its
beta contraction incorrectly inserted reflected pure-radical labels
into the active Fock word. The typed v2 replay in
`actual-image-curvature-fourform-typed-scalar-unit-20261031.md`
corrects the word and finds nonzero unit coefficients. This file
preserves the failed reasoning for audit only.

The old polynomial curvature module has minimal parameter modules
`330`, `1408`, and `1144`, in polynomial degrees 2, 3, and 4. A
physical upper-index highest vector `A=v1 wedge v2 wedge v3 wedge v4`
must not be inserted into `Gamma_upperI C^-1` without lowering its
four tensor indices first. The direct gamma matrix test distinguishes
the two assignments: `Gamma_[v1 v2 v3 v4] C^-1` has formal support
`D0 wedge D1`, while `Gamma_[w1 w2 w3 w4] C^-1` has support
`D30 wedge D31`. The latter is the metric-raised gamma candidate for
the physical `A_I` source. These have different radical degrees.
The q1 theta18 source audit independently shows that the cyclic
bridge reverses the naive momentum boost. Consequently this note
makes no physical low-`N` stopping claim until the input-index adapter
and boost ledger are fixed.

| Generator | q | theta level | Target copy | Formal status |
| --- | ---: | ---: | --- | --- |
| Four-form `00010` | 0 | 28 | one `00010` | Gamma-v formal diagnostic zero; physical Gamma-w test open |
| Four-form `00010` | 0 | 30 | one `00010` | Gamma-v first exterior descendants zero; physical Gamma-w test open |
| Fermion `01001` | 0 | 29 | one `01001` | Physical variance under independent audit |
| Weyl `02000` | 0 | 30 | absent | No direct copy at this level |

Momentum-dressed channels are not excluded by this table. They
require a separate source-variance and boost ledger before a
low-`N` stopping rule can be used.

## Exact four-form test

For the **formal Gamma-v diagnostic only**, the exact pinned matrices
give the bivector with only `(0,1)=-1` above the diagonal. Its
invariant `L` wedge has 14 nonzero formal terms, each with three
radical and one active label. This does not establish that it is the
source image of the declared physical upper-index `A`.

The saved complete scalar beta covector from the theta22 Weyl
preflight is valid independently of that preflight's failed external
Weyl source line: its own 143,360-cell construction, normalization,
and independent association replay passed. Evaluating it against
every one of the 14 four-form terms gives **zero term by term**. Eight
beta entries on these radical triples are nonzero, but the active
word action never reaches them. Exact optimized-word and direct
Fock-action implementations agree on all `14*256=3,584` input
states. However, this replay's active word was formed as
`reverse16(all radical labels) | active labels`. That is not the
operator associated with pure radical factors. The beta index already
records those factors, so the active word must contain only actual
active labels. The reported zero is therefore invalid even as a
formal-symbol conclusion. It also used the wrong physical input
index variance.

The theta30 Gamma-v primitive is the same raised bivector
`-D_0 wedge D_1`. Its first formal radical exterior descendants are
the 14 triples `D_0 wedge D_1 wedge D_a`, `2<=a<=15`.
The same active-word error invalidates the claimed annihilation of
these terms. No negative statement survives this diagnostic.

Receipt:
`actual-image-curvature-fourform-theta28-scalar-negative.json`,
SHA-256 `97f9a0ad6af89b306ef3e021e8cf11d3b2783c669e54544c31f52c4c4f0225ca`.

The corrected positive typed gate supersedes this note. Source
membership in `C_sigma`, curvature-generator relations, and the full
polynomial comparison remain open.
