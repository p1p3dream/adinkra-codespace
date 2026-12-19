# Full old gravitino gauge quotient at generic nonnull momentum

For either constraint branch `C_sigma`, there is a homogeneous local
source map from the old vector-spinor field to the scalar-source module
whose `Fhat120` image descends through the old gauge transformation
`delta psi_a=p_a epsilon` and is injective on the **320-dimensional
generic-nonnull gauge quotient**. This is a component-map result. It is
not a supersymmetry chain map or an off-shell supergravity construction.

## The tested source family

All source terms have combined grade `theta degree - 2 momentum degree
=17`: q0 at theta17, q1 at theta19, and q2 at theta21. The seven
gauge-active columns are the complete saved q<=2 active family: three
q0 columns, one q1 symmetric spinor column, one q2 active spinor
column, and two q2 `30001` columns. The exact pure-gauge matrix of
`Fhat120`, `M_sigma`, and `N_old` has rank 5 and a two-dimensional
kernel for each sign and each Spin(10) gauge-spinor chirality. The two
chiralities have the same coefficients. The seven-column four-mode
seal is `psi-gauge-active-q2-stream-v1/seven-gauge-seal.json`.

The transverse Spin(10) quotient is

```
16+ + 16- + 144+ + 144- = 320.
```

On the two trace-spinor types, add the q1 alternating `00001` and q2
inert `00001` columns. Their complete `M_sigma/N_old` matrix has rank
3 on the four-dimensional span of the two active-kernel generators
and these two inert columns, leaving one line per sign branch. The
same line works on both `16` chiralities, and its `Fhat120` image has
360 nonzero cells on each. The exact receipt is
`psi-gauge-active-q2-stream-v1/trace16-source-rank.json`, SHA-256
`7b5fb6c368211181927942c75b64a95ee8b7e42b4f445cb64ab15b84c070b789`.

The remaining `01001` maps and the q2 inert `11001` copies vanish on
the trace-spinor types by the Spin(11)-to-Spin(10) branching: their
targets contain no Spin(10) `16`. They are gauge-inert, so a `01001`
correction can repair the `144` equations without changing either
the gauge or trace tests. The `11001` copies are not needed for the
positive witness and have not been GPU-screened for source membership.

## The 144 correction

The q2 inert theta21 `01001` highest source is the invariant Lefschetz
wedge `L` of the **individual** theta19 `01001` copy-2 highest. It is
not the wedge of the constrained q1 copy-1-plus-four-copy-2 line, which
vanishes. Its transverse `144+` and `144-` source vectors each have
7,150 terms, and the opposite source is the even-momentum Weyl
transport `+w5` of the first. The independent abstract
`Sym²(V) tensor V tensor S` calculation gives a nonzero physical
`z² v1 e0` coefficient 4 in the unique `01001` D5 `144+` highest.
An independent PBW export equals minus the Lefschetz source on every
mask in both chiralities. Thus the nonzero q2 field Hom normalization
is fixed consistently across chiralities. The independent audit is
`actual-image-psi-q2-full320-independent-audit.json`, SHA-256
`f4ad6e2af1cca43cffdaee05d811622cb9a330b0e0ef1ebdf3a3c6fb2efcc12e`.

All `00001` target columns vanish on the two transverse `144` types
by the same branching rule. Thus the `144` source equation involves
only q0 `10001`, the two q2 `30001` copies, q1 `01001`, q2 `01001`,
and the unused q2 `11001` copies. Setting the latter coefficients
to zero defines the witness tested here.

Normalize this q2 `01001` source by that nonzero Lefschetz vector.
Relative to the trace-surviving active line, add `x` times q1 `01001`
copy 1 and `y` times q2 `01001`. The exact solution is

```
           x                       y
C_+   -61670794185/2             3663800140
C_-   -530269785045/2            4857072220
```

The same pair works for `144+` and `144-`. The source normalizations
used in the exact join are: q0 `10001` transverse source `11/2` times
its saved payload, q2 `30001` transverse sources `1/6` times their
saved payloads, q1 `01001` copy 1 `+2/9` on `144+` and `-1/9` on
`144-`, and q2 `01001` in the declared free Hom scale. These factors
are needed; combining unnormalized highest vectors would not establish
a field map.

For each sign branch and each `144` chirality, two exact `N_old`
pivot rows determine the displayed `x,y`; their determinant is
nonzero. Direct integer recombination then checks **all 54,526**
nonzero source rows and gives `N_old=0`. Every constituent `M_plus`
and `M_minus` stream is zero on the `144` highest, so `M_sigma=0` as
well. The resulting `Fhat120` image has **8,791 nonzero cells** on
each `144` highest. The exact all-cell receipt is
`psi-transverse-144-stream-v1/full320-rank.json`, SHA-256
`54b148cff5e3adc35d34c6ed8bd03f1acf00dcd25c97accc9ce02627a2bcf596`.

The q2 `01001` GPU source stream is byte-identical in normal, replay,
memcheck, and synccheck modes for both chiralities, with zero sanitizer
errors. A one-coefficient mutation changes the `N_old` nonzero count
from 54,526 to 56,118 and exposes a new first residual at cell 5,163.
The final four-mode and mutation seal is
`psi-transverse-144-stream-v1/full320-seal.json`, SHA-256
`df8f38f07d3ebb1c3e6e7ace41d842a9e4ca20dec8b2ac14d2ad1ca8137ca808`.

## What follows and what does not

The source maps are polynomial and Lorentz-equivariant. The gauge
composition and source constraints vanish on both Spin(10) highest
vectors of every irreducible type at `p=z`, hence on their full
Spin(10) modules. Homogeneous scaling and complex Lorentz transport
give the identities on the nonnull locus; polynomial density gives the
zero identities for every momentum. No inverse power of `p²` occurs.
The nonzero `Fhat120` image on each inequivalent irreducible
`16+`, `16-`, `144+`, `144-` makes the map injective on the 320-dimensional
generic-nonnull quotient.

The saved metric and three-form maps independently retain the old
bosonic gauge quotient of dimension 175. Because even and odd target
parities cannot cancel, these three sector maps yield a **graded
`175|320` generic-nonnull component bridge** into the actual constrained
image. This is not a quotient or submodule claim for the 32-supercharge
action. In particular, the old component supersymmetry laws do not
close off shell, and no intertwining equations for this bridge have
been solved. The known null metric socle obstruction remains. No
generic-null physical `44+84|128` retention, invariant action,
auxiliary-field completion, or irreducibility result follows.

The next decisive tests are a generic-null image-lattice test of these
component maps and an explicit 32-supercharge chain-map equation for
the proposed lifts, with any necessary auxiliary source modules
declared before a full operator search.
