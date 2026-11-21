# Frozen omitted-form injection screen

September 13, 2026. Extend only the previously fixed curl20 test.

Keep every old793 seed injection unchanged. Add exactly:

- the L1 injection on one additional ordinary four-form330;
- L1 and L2 on two ordinary five-form462 copies.

Here L1 is Gamma_a Gamma^I e_alpha X_I and L2 is the signed sum over
output index a in I of Gamma^(I without a) e_alpha X_I, as in the saved
Euler-factor injection library. The resulting bosonic tensor seed has
dimension2047=1+2*(11+55+165+330+462). No hooks are added.

For every copy use the same fully antisymmetric curl contractions of
gamma ranks p-2,p,p+2, with absent negative ranks omitted. The rank6/7
words for p=4/5 are retained directly in the pinned11D Clifford basis.
There are29 explicit coefficient channels. This screen makes no claim
beyond their span. Column order is increasing form degree, L1 before L2,
then wedge, one-contraction, two-contraction when present. Thus the old
four-form L2 columns are shifted by the three new L1 columns, not changed.

The target remains the necessary all-charge equation S(L,V)=2B I on the
full vector-spinor gauge quotient, at the same timelike canonical gauge.
No old-law modification, source embedding or equation-of-motion
restriction is introduced.

The exact witness protocol is inherited from curl20: three-prime sample
RREF, rational reconstruction, exhaustive coefficient-relation or
candidate verification, and separately verified coefficient/augmented
minors. At most four complete int64 residual vectors are stored together.
All29 primary products are checked integral and bounded, and independent
int64 sampled products are evaluated for every channel.

A positive result supplies this necessary coupling only. The auxiliary
bosonic blocks and the scalar-U source joins remain unproved. A negative
result excludes only this explicitly expanded form span and does not
exclude the canonical11264 tensor upper construction.
