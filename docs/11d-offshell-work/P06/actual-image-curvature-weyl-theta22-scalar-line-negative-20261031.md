**Physical-index adapter review pending (31 October, 23:37 UTC).** The historical `line_bad=1` failure below is exact. The later raised-coefficient `N=7` bound has not yet been rechecked under the typed B/Z curvature-index adapter, so this note must not be cited as excluding a physical Weyl-channel map.

# The saved theta22 Weyl route does not join the physical scalar line

The first proposed polynomial comparison from the old on-shell Weyl
curvature sector to the rank-120 image's physical selector kernel used
the unique theta22 `02000` Weyl channel. Its frozen screen input was
`p=v1`, `h=v2²`, with physical curvature
`W=(v1 wedge v2) tensor (v1 wedge v2)`. The old preflight produced a
nonzero invariant scalar projection, but failed its physical-line
test. That failure is substantive, not a missing normalization.

## Exact failed-line witness

The v2 preflight report has `line_bad=1`. Its full logged nonzero
physical coordinates are

```
index       projected P        declared v2² line h
  0           -720                  1024
  1            720                 -1024
  8           720 i               1024 i
```

The two diagonal entries have one common ratio. The imaginary
off-diagonal has the opposite ratio. The exact cross product at
indices 0 and 8 has imaginary part `1,474,560`, not zero. The
independent Lie audit already found eight failed intended Cartan
identities and sixteen failed intended raising identities, with
opposite-weight diagnostics zero. The source `C Gamma_[3]` transforms
contragrediently, not as the formal PBW coefficient required for the
declared `v2²` polarization. Relabeling the output as the conjugate
polarization would not validate this input map.

## Raised-coefficient correction

The correct upper-coefficient variance is `Gamma_[3] C^-1`, with the
same physical momentum and the 32-label cyclic bridge fixed by the
later regular-source proof. The saved quartic payload has eight
nonzero masks, each entirely in the 16 active labels. Applying the
exact complementary charge-label map sends these eight masks to

```
60, 90, 102, 105, 150, 153, 165, 195,
```

each entirely in the 16 radical labels. Wedging with the invariant
`L³/3!` adds three radical labels and three active labels, so the
properly raised theta22 source starts at radical degree **N=7**, not
the N=3 that would give a unit physical scalar. The already proved
scalar-image row gives a lower bound `s^((N-3)/2)`, so any scalar
component lies in `s²` times the primitive image lattice. It may
vanish entirely. It
does not supply the required unit class for this fixed Weyl-screen
channel. The unique Weyl copy at theta22 leaves no second map at
that same source grade and Lorentz type whose coefficient could be
tuned to reverse this result.

The small exact replay is
`actual-image-curvature-weyl-theta22-scalar-line-negative.json`,
SHA-256
`350321c7a9da537f15208b7b4abe37ae81d861f7d917367d507eced8450f8ea3`.
It binds the original quartic payload, failed v2 preflight, four-mode
Lie audit, source-variance analysis, corrected cyclic bridge, and
theta22 character inventory. It does not turn a failed preflight into
a success seal or launch a new GPU job.

This is a **bounded** negative for the smallest named curvature
comparison channel. It does not exclude a different source grade,
momentum-dressed curvature embedding, compensator, or a complete
polynomial map between the old physical curvature module and the
selector kernel. Such a map still needs a typed operator and
relation-preservation contract before a large calculation.
