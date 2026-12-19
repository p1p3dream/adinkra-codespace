# U1234-R5-L1 exact runtime receipt

The corrected first-four H-TN U, row-5 right-correction unit and first-left-amplitude pivot are fixed. All six normal coordinates remain free. The localized profile plus seven correction rows and three amplitude rows is run over Q(i), with auxiliary variables used for quadratic incidence and explicit unit equations.

Resource snapshot: 2026-12-03T02:57:40Z; Apple M4 Pro, 48 GiB; Singular 4.4.1. RSS is current resident memory, not peak. Both calculations are local CPU processes.

## Profile plus 7+3

`Singular -q /tmp/p05_fixed_u_quad_qi.sing`

PID 98858, elapsed 08:52, CPU time 8:50.42, 98.9% CPU, RSS 2,064,560 KiB (1.97 GiB). Input SHA-256 `42aa30ad5a41b3bc86d6cae8c5c8589b7c92825678917fe3ffe745601085e9cf`.

Literal input construction returned successfully. Last completed emitted protocol marker: `3M[100,bbbbbbbbbbbbbbbbbbbbbbbb100](70085)`. No basis-return marker or parser error appears in the run log. No new trace write for 205 seconds at this snapshot. The marker refers to the degree-three basis computation; its parenthesized value is reported as an opaque solver trace, not a rank.

## Previously started augmented probe

`Singular -q /tmp/p05_fixed_u_targets_qi.sing`

PID 5617, elapsed 02:20, CPU time 2:19.26, 100.0% CPU, RSS 1,437,392 KiB (1.37 GiB). Input SHA-256 `9ac4322f31fc28d43e690832afbe7f0c9a20ef49268fdbfe2edfdec288d44038`.

Literal input construction returned successfully. Last completed emitted protocol marker: `3M[100,bbbbebbbbbbbbb69](359118)`. No basis-return marker or parser error appears in the run log. No new trace write for 3 seconds at this snapshot. The marker refers to the degree-three basis computation; its parenthesized value is reported as an opaque solver trace, not a rank.

The current gating calculation has returned no dimension, unit certificate, or survivor. The augmented run is a stronger probe already started previously, not an inference that the pretarget chart survived and not a new launch.
