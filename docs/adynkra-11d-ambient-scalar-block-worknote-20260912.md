# Ambient scalar curvature blocks: closed extension branch

Final update: theta 29 extends, but theta 28 rules out the complete ambient
polynomial extension of this fixed comparison. See
`adynkra-11d-theta28-ambient-obstruction-20260912.md`. The candidate notes
below are retained as history, not an active later-theta roadmap.

Update: the one-channel candidate below failed, but the corrected two-channel
formula passed the complete source join. See
`adynkra-11d-theta29-curvature-extension-20260912.md`.

September 12, 2026. Candidate analysis, not a completed extension claim.

The full constrained construction does not require expanding its enormous
gauge matrices. A more practical next question is whether its individual
curvature blocks extend to polynomial operators on the ambient scalar
component space.

## A finite theta-support observation

Use normalized antisymmetric Clifford words rather than ordered PBW words.
Under the top-theta cyclic identification,

```
Q_[a1...ak] omega = partial_a1 ... partial_ak omega.
```

All contraction terms cancel because the Clifford translation form is
symmetric and the word is fully antisymmetrized. Radical pair factors
have zero contractions with every charge. Therefore

```
Q_[a1...ak] D(r) D(s) omega
 = partial_a1 ... partial_ak partial_r partial_s omega.
```

The physical quotient has only sixteen active Clifford generators and
its radical charges vanish. Its antisymmetric words of length greater
than sixteen are zero. Consequently the scalar comparison vanishes on
all theta levels below fourteen. Levels above thirty are absent from C.
Only theta levels 14 through 30 need an ambient extension for this
particular comparison. This is not a universal superfield cutoff.

The four-form seed at theta level 30 has a constant ambient extension:
contract the complementary spinor bivector with C Gamma_4. The next
nontrivial test is the fermionic curvature block at theta level 29.

## A specific candidate, not a new operator-family scan

Let Phi be the already certified 1408-valued map from a spinor times a
four-form. Define a fully alternating spinor-three tensor

```
Y(a,b,c)=Phi(a,b^T C Gamma_4 c)
        -Phi(b,a^T C Gamma_4 c)
        +Phi(c,a^T C Gamma_4 b).
```

Test whether, on source tensors `a wedge r wedge s` with r,s in the
radical, `slash(p) Y(a,r,s)` is a nonzero constant multiple of the
curvature descendant `Q_curv(a) m(r,s)`.

The test must cover the entire 32-by-120 radical-pair source at the pinned
null momentum, with every two-form-spinor output, not just one physical
polarization. A successful full join, together with the displayed Lorentz
covariance, would give the identity across the nonzero null cone. That
would construct one genuine ambient polynomial block. It would not prove
that all theta blocks extend or that ambient supersymmetry intertwining
holds outside C.
