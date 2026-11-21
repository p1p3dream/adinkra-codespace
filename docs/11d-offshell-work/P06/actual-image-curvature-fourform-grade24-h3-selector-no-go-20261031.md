# Grade-24 four-form: scoped h3 selector obstruction

> **STATUS: UNDER REVIEW, selector no-go withdrawn.** The correction-space argument omitted the Spin9-active third Morita dual spectator. The exact source ranks and right-Q target cells remain valid, but the listed first-two-factor type768 correction inventory is not complete for the total module. No selector exclusion follows until the triple-factor correction image is checked.


**Status:** raw target and first-two-factor correction diagnostic only. The
corrected right-Q target and reduced source-side rank have independent exact
replays; the complete selector preimage is unresolved.

Let T be the unique homogeneous grade-24 constrained-source map
from the unrestricted four-form A330, with six-channel coefficients
(-3,-10,-2,26,0,154). Its restriction to the old curvature module
G4=im(P_G), P_G=epsilon iota, is a well-defined grade-20 parameter map.
The earlier positive result is unchanged: T|G4 is nonzero and injective
on the physical Spin9 84 at the fixed generic-null frame. The question
here is whether that image is killed by the radical supercharges in the
**intrinsic constrained image fiber** I_sigma/s I_sigma.

Take p(s)=v1+s w1, s=p², B=v2 wedge v3 wedge v4, and A(s)=p(s) wedge B.
The exact source jets of T(A(s)) have only h=2j+N values 3,5,7, where
j is the s-order and N the radical PBW degree. At h=3 the source is
the sum of (j,N)=(0,3) and (1,1). Under the saved boost transport,
radical-Q vanishing at h=3 requires an integral constrained source
C2, supported only at (j,N)=(0,2) or (1,0), satisfying

    F(1) C2 = Q_r(1) F(1) B3.

No negative s-powers are allowed in the intrinsic image lattice.

The tested first-two-factor correction space has two Spin9 type768
copies at N=2. The omitted third Morita spectator can couple other
first-two-factor irreps to total type768, so this is not the complete
correction space. N=0 also needs this triple-factor audit. At N=2,
physical128 tensor Lambda2(16) has exactly two reduced type768 copies. A
14-column exact highest-weight calculation, gamma-trace projection,
and typed physical/Fock export span both. The common N_old constraint
has an exact rank-two witness on those copies:

    [ 0, i 752198925586268160000 ]
    [ i 200586380156338176000, i 451319355351760896000 ],

with determinant
150880859640836315938977694781276160000000. Thus no nonzero reduced type768 N=2 source in the tested two-copy
subspace lies in C_plus or C_minus. Other total-type768 correction
channels remain untested.

The corrected target computation uses the **cyclic order**, not the
rejected earlier diagnostic. On Fock input 54817, the rotated highest
radical numerator g0-g16 acts on the right first and gives
state 54816 with coefficient -2. The unit-rotated h=3 source T then
acts, followed by the archived left curvature projector
P_|q|6(A+660). The resulting F T r operator has nonzero entries

    state 26898: -20275200
    state 38433: +20275200

up to the common source scale 16 and radical factor sqrt(2).
The supersymmetry convention Q_r X=-alpha(X)Xr adds one overall minus.
The calculation checks every paired-antisymmetry term relevant to the
selected input and includes a source-coefficient mutation. The
rotated radical generator and B are each killed by all four Spin9
raising roots. Their summed doubled highest weight is (3,3,3,1),
which occurs only in the top 768 of 84 tensor 16.

The h=3 type768 radical descendant is nonzero. Whether a constrained
h=2 preimage cancels it is **open** after the spectator correction.
The generic-nonnull rank330 injection and fixed-null physical84
overlap are unaffected.

Exact inputs:

- actual-image-curvature-fourform-grade24-selector-weight-preflight.json
- actual-image-curvature-fourform-grade24-h3-type768-highest.json
- actual-image-curvature-fourform-grade24-h3-type768-physical-source.json
- actual-image-curvature-fourform-grade24-h3-type768-nold-rank.json,
  SHA-256 2652bac94dd56d839a9a0e28e803e553690f9c16606beda7c5ee8e612ee3e9c7
- actual-image-curvature-fourform-grade24-h3-type768-nold-independent-audit.json,
  SHA-256 7a137bcdd20ffc49a31cca6f65708a2e2f777aa2cbab84af8956a895b40761ef
- actual-image-curvature-fourform-grade24-h3-type768-right-q-obstruction.json,
  SHA-256 90bb94848e9cff629124dabaad86500c201b92b0e165091203308530544daf99
- actual-image-curvature-fourform-grade24-h3-right-q-independent-audit.json,
  SHA-256 81aea1652e74e6df0d3ae40d57d76c8de363e54a32167d0b6624b81320f84644
- actual-image-curvature-fourform-grade24-h3-orientation-supersession-20261031.md
