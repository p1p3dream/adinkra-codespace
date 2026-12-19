# Grade-28 and grade-30 four-form source-map obstructions

This finite result concerns Lorentz-equivariant polynomial insertions
from an unrestricted four-form parameter `A` (`00010`, dimension 330)
into the ordinary scalar source, homogeneous in the pinned grade
`theta degree - 2 momentum degree = 28` or `30`. It does not exclude another
source grade, an on-shell-only domain, a compensator, or a different
parent.

There are only three possible theta/momentum pairs:

| theta | momentum degree | Complete Hom result |
| ---: | ---: | --- |
| 28 | 0 | One `00010` copy, the invariant `L wedge Z(A)` |
| 30 | 1 | One `00100` copy, proportional to `p interior A` |
| 32 | 2 | None |

The first count follows from the exact exterior-spinor inventory.
For the second, `V tensor Lambda4 V` decomposes into `Lambda3 V`,
`Lambda5 V`, and the tracefree `(2,1,1,1)` hook, while
`Lambda2 S=1+Lambda3 V+Lambda4 V`. Their only common summand is
`Lambda3 V`, obtained by contracting `p` into `A`. At theta32, a
scalar would require `Lambda4 V` inside `Sym² V`, which is absent.
These are representation channels, not assumed source solutions.

At nonnull `p=z`, take `A=v1 wedge v2 wedge v3 wedge v4`. It is a
transverse `Spin(10)` four-form, so `p interior A=0` exactly. The
sole possible q1 correction therefore vanishes on this input. The
q2 channel is absent. In one exact Fock block, the typed q0 source
has `N_old` residual first cell `10607=-199680`, with 24,128 nonzero
cells in that block. Thus no choice of grade-28 coefficients with nonzero q0
component can map this unrestricted `A330` into either `C_+` or
`C_-`. A q1-only map may exist, but it vanishes on the physical
transverse test and cannot carry this four-form channel.

At grade 30, the only possible terms are theta30 q0 and theta32 q1.
The latter has no scalar Hom because `V tensor Lambda4 V` contains no
trivial summand. The former is the typed `Z(A)` source, whose exact
`N_old` residual has first cell `10607=-33280` and 24,128 nonzero
cells in the same block. Hence no nonzero homogeneous grade-30 unrestricted `A330`
polynomial source map lands in either branch.

The same obstructions hold on the fixed split null DVR line
`p(s)=v1+s w1`: the fixed `A` has nonzero transverse component
`(v1-s w1)/2 wedge v2 wedge v3 wedge v4` over the fraction field.
The nonzero equivariant `N_old` response on irreducible transverse
`Spin(10)` `210` is injective, and its image cannot cancel a
longitudinal `120` response. This is a fraction-field nonvanishing
argument, not a pointwise null-kernel inference.

The independent fixed-frame scalar-line test remains positive:
formal radical words on the raw q0 source yield a unit scalar
coefficient. That anchor does **not** make the raw source satisfy the
constraints. The source-isotypic scalar projector gives a separate
local constrained representative, not a homogeneous global
four-form map.

Exact Hom receipt:
`actual-image-curvature-fourform-grade28-hom-no-go.json`,
SHA-256 `0334f5b086b3686ee0eaa9b04f51a3f36791bc6099e2c7e7fe335fb0dc23d9c0`.
Raw GPU seal:
`curvature-fourform-raw-membership-v1/seal.json`,
SHA-256 `81900acdc1d8867f35a011b0fa86598c90daf41bea04f8652aa40c8f61bb408a`.
