# First-derivative gravitino gauge-active source obstruction

At the reference nonnull momentum `p=z`, the complete first-chirality
gauge-active `Fhat120` Ward kernel through one derivative has two
generators. One is the undressed trace combination
`R=13 Omega16 wedge epsilon+2560 L8 wedge epsilon`. The other is the
correctly graded mixed theta17 plus `p`-theta19 combination `W` with
source coefficients `(-13,13440,-21120)` in the archived
`(10001 G,00001 L8,theta19 00001 L9)` order. The full theta17
three-column image has rank two, and the theta19 symmetric column lies
in that image because `W` has zero filtered image. Thus these two
independent sources span the four-column gauge-active Ward kernel.

The field-to-D join uses reversal sign `+1` at theta17 and `-1` at
theta19. The corrected `W` payload and its four-mode ambient image
receipt include this sign. Each source was separately assembled by two
exact PBW methods, then tested against all relevant `M_+`, `M_-`, and
`N_old` cells. The same matrix indexing permits a two-row witness:

| Source | `M_+` at cell 782990 | `M_-` at cell 782990 | `N_old` at cell 8511 |
| --- | ---: | ---: | ---: |
| `W` | -1065512448000 | -456648192000 | -4113408000 |
| `R` | -91329638400 | -39141273600 | -239616000 |

The exact determinant of the `M_+` and `N_old` rows across `(W,R)` is
`-120362234491699200000`; the `M_-` and `N_old` determinant is
`-51583814782156800000`. Both are nonzero. Therefore no nonzero
combination of these two gauge-active Ward generators belongs to
`C_+` or `C_-` on the first-chirality gauge-highest input. This is a
necessary source obstruction, not a physical gravitino no-go.

The complete theta19 first-derivative Hom space has four channels: one
symmetric `00001` gauge-active channel, one alternating `00001`, and two
alternating `01001` channels. The three alternating channels vanish as
source maps on `psi=p tensor epsilon`, so they cannot change this
gauge-highest residual. They may still provide a gauge-descending map on
transverse gravitino components. Their `M/N` membership and `Fhat120`
image are separate open tests. Higher derivative corrections are also
outside this bound.

The two sources and all four replay/sanitizer reports are hash-bound in
`psi-q1-gauge-active-membership-v1/seal.json`. Both sanitizers reported
zero errors for each source. No generic-null physical320 retention or
off-shell closure follows.
