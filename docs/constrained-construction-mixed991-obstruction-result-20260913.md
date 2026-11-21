# A two-coordinate witness excludes completion of the frozen 991 laws

September 13, 2026. Exact mixed-block obstruction for the complete m family.

## Compact witness

Use p=(1,0,...,0), charge q=e0 and beta=B(q,q)=1 in the pinned basis.
On the ordinary 320-coordinate gravitino gauge quotient, take

```
v=e17+e288 = psi_(1,17)+psi_(10,0).
```

All 175 original bosonic outputs of b_q v are zero. Nevertheless,

```
(600 E_chi,q m_q v)_(chi01,spin0) = -5376.
```

Therefore E_chi,q m_q v is nonzero. Since s_chi,q b_q v=0 for every
possible map s_chi,q, no choice of s_chi repairs the mixed chi<-psi
anticommutator for these fixed laws.

The device directly exports the integer input 3v and output -16128.
Dividing both by three gives the compact witness above in characteristic
zero. The complete input, intermediate m image and chi output are retained
in the sealed payload and independently replayed.

## Why every remaining m solution is excluded

The curl991 coefficient matrix has exact rank 11 on 13 columns. Its
complete two-dimensional homogeneous kernel is supported only on the
scalar and pure-L1 copies. E_chi is identically zero on those copies and
nonzero only on the mixed three-/four-form copies.

The mixed gate reads the bound coefficient payload and checks that all
six mixed-copy coefficients vanish in both homogeneous vectors. Combined
with the exact block support of E_chi, this proves E_chi kills both kernel
directions as complete maps at every charge. This is not a sample of their
action and does not merely show that two basis vectors fail separately.

Consequently the nonzero witness is unchanged under every affine choice
of m still satisfying the original FF equation in the thirteen-column
curl span. The current fixed b,f,l,E architecture has no completion by
choosing s or n alone.

## Independent kernel-b construction

The device verifies b_q f6_q=6 I_175 and constructs

```
K=6 I_320-f6_q b_q.
```

Every entry of b_q K is exactly zero. Its column 17 is exactly 3v.
The full restricted matrix

```
R=E_chi,q (600m_q) K
```

has 15407 nonzero entries. The first is R_(0,17)=-16128. The test also
replays the complete witness independently through m and E and checks
b(3v)=0 again. No approximate nullspace or rank extrapolation is used.

The nonzero chi output lies in the actual gamma-traceless 1408 subspace:
the projector's idempotence, full gamma trace and trace are verified, as
are both E maps' gamma traces. The ambient 1760 array is only its explicit
coordinate representation, not an unconstrained extra fermion.

## Scope and repair boundary

The positive original FF and B<-X identities remain valid. They were not
false positives; the next mixed equation is an independent obstruction.

This exclusion retains the pinned old b,f, fixed l and lower E/D laws,
and complete thirteen-column curl m span. It assumes s descends through
the original bosonic gauge quotient and no new chi gauge equivalence
identifies this nonzero output with zero. It places no finite ansatz on
s: the kernel-b restriction eliminates s exactly.

Possible repairs must change an explicit premise, such as adding new
bosonic paths into chi, changing lower couplings or old laws, enlarging
the m span, or introducing a justified source/gauge constraint. Merely
choosing another combination of the existing m vectors or solving a
larger s system cannot repair this witness. It is not an unrestricted
no-go for ordinary-scalar subquotients or 11D supergravity.

## Receipt

Both-host seal:
`results/constrained_construction_mixed991_v1/sealed_report.json`

SHA256:
`1d0e876920047871a5560ae1eb43c7350a509de4312a884630b1c987f8e87cdd`

All prerequisites and independent product/witness checks pass.
Maximum E and 600m entries are 56 and 45; the proven exact tensor-core
accumulation bound is 1249920, below 2^24. The subsequent restriction and
witness products use int64 arithmetic.

Modes: normal 0.363s, memcheck 0.664s, synccheck 0.538s, replay 0.294s.
All four reports and payloads agree. All 30 input/artifact bindings were
verified after retrieval. No auxiliary tower was launched.
