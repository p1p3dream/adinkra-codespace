# Exact P13 split and bounded zero on the certified seven-Q state

## What is now checked

The historical theta13 highest basis splits exactly as

    normalized primitive P13 = - copy2,
    literal L^5 P3 = 120 copy1.

Both original labels are preserved. Their coordinate rows 0 and 100 have
independence determinant -420. The Lambda image on their span has rank one.
The primitive combination has 145065 nonzero coefficients, maximum absolute
coefficient 9900; the inherited vector has 5148 nonzero coefficients.
The exported payload contains the normalized primitive coefficients, both
original Lambda images, its complete zero Lambda residual, and the inherited
vector and Lambda image. The latter equals 45 L^4 P3 without renormalization.

All 226652 masks agree with the saved ladder bases. Independent scatter/gather
checks cover 260880 contraction coordinates and 1427403 highest-equation
coordinates. The invariant Weyl pairing sign is checked on all 161432 theta13
masks. Every error counter is zero. This is exact signed-integer arithmetic,
not a modular rank extrapolation. The contract gives operation bounds; the
witness accumulator has a GPU-checked conservative overflow guard.

## Actual-source restriction result

For the SAME previously certified state

    Y = Q'_11 Q'_13 Q'_14 Q'_16 Q'_31 Q'_1 Q'_30 h0,

at physical momentum e10, the invariant pairing is

    B_13(W_13 P13, Y_13) = 0.

Both the source-oriented full-Q expansion and transpose-row expansion agree.
There are 66476 nonzero path contributions, not an empty or zero-input test.
Deleting the complete row-coordinate contribution at index26 changes the
ordinary dot from zero to -786240. Its independent recomputation agrees.
The h0 maximum is1320 and 293816 nonzero source coordinates are inspected.

The fixed pairing is minus the ordinary dot because W=-C and degree13 is odd.
It is not a claim that a freely selected coefficient has invariant meaning.
The old source certificate provides both current constraint identities and
Q-stability under the exact Gaussian dilation; the new gate checks this
specific primitive extraction, not those enormous global operators again.

## Validation receipt

All four modes agree on report and payload:

| Mode | Wall seconds |
|---|---:|
| memcheck | 3.580113 |
| synccheck | 0.489962 |
| normal | 0.288098 |
| replay | 0.271294 |

Both sanitizer summaries report zero errors. Shared GPU locking was used.
Payload SHA256:
`4fe360d014f366aa6287c511a0963d5c956c8f83059d4c66834bfce2d00590ee`.

## Strict boundary

This proves a primitive-copy split and a ZERO degree13 pairing on one known
constrained state. It does not prove that P13 is absent from the constrained
source. In particular the degree17 L^2 P13 and degree19 L^3 P13 extractions
on the other degree components of Y have NOT been tested by this producer.
The old P3 filtration obstruction is separate. The previous nonzero r560(Y)
remains -400/539 and is not contradicted by this degree13 zero.

No physical1408 tensor normalization, equality of source maps, full target
SUSY join, gauge quotient, or irreducibility is certified. The endpoint must
respect the existing direct-scalar generic-simplicity obstruction.
