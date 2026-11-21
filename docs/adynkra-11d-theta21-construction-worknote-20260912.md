# Theta-21 comparison: construction worknote

September 12, 2026. This is a progress record, not a new global certificate.

## Verified remote inputs

The theta-22 Weyl and four-form comparisons are closed in the fixed
on-shell, constrained, derivative-dressed category. The main session
index has 46 suites passing local and remote integrity audits.

The full theta-22 bosonic seed export, TH22BOS1, completed full memory
and synchronization checks and two exact ordinary replays. It retains
all tensor coordinates on the boost-bounded r<=2 source prefix.
Its primitive Weyl divisors differ from the determining-coordinate
TH22TOP1 divisors. They must not be interchanged.

The theta-21 export, TH21BAS1, then passed the same remote checks.
It contains 14 primitive degree-five fermion operators and the
independently descended physical target. No fit defines that target.
The 14 operators are

```
Ai     = P90 Alt11(6 Q_C,W Wi) / di,  i=0,...,6,
A(i+7) = P90 Alt11(6 Q_C,G Gi) / d(i+7),  i=0,...,6.
```

Wi and Gi here are the primitive full-tensor TH22BOS1 operators.
The primitive divisors are

```
540,540,540,540,540,540,540,
180,180,180,180,36,180,36.
```

The incoming physical targets are 3 F_C. Nine active omissions and
the factor six give 162 F_C before normalization. The independently
computed target divisor is 864, so the normalized target is
T21=(3/16) F_C. The target also passes P90 T21=90 T21.

The prefix has 1,505,296 sources: 4,368 with r=0, 128,128 with r=1,
and 1,372,800 with r=2. A 4 KB byte lookup and exact GPU combinatorial
ranking replace the degree-dependent global inverse array. The export
checks this lookup against every old degree-ten source and constructs
and checks every new degree-eleven source.

## Next calculation, not yet certified

Fit the 56 columns

```
Ai, Ai E0, Ai L0, Ai E0 E0,  i=0,...,13,
```

against T21 on 512 determining-sector samples. Freeze any exact
rational solution, test 1,024 independently selected sources without
refitting, then check all 9*1,372,800 determining coefficients.

The all-source verifier is drafted with signed-128 precombinations
and a device-checked conservative absolute-sum bound below 2^125.
Independent sorted exterior actions and a direct uncompressed mixed
action test the new degree-eleven source operations. These checks
must actually run and pass before a global identity is claimed.

LAN SSH temporarily stopped returning a banner during artifact retrieval.
It recovered without a restart. The initial fit has matching rank 16
with and without the target at three primes, but its first coefficient
normalization exceeded the checked int64 common-denominator bound.
This is a reconstruction failure, not an obstruction or a verified identity.
A reordered exact fit is the next test. Ping and
the machine's ordinary HTTP service still respond. Tailscale requests
fresh authentication. No restart or workload cancellation was made.
The interrupted local bosonic payload is explicitly marked incomplete
and must pass manifest hashes after retrieval resumes.

## Scope

A successful identity R|C=c p_f p_e T21 would give

```
F2 = 16/(3c) SymTr0(R).
```

The existing boost lemma applies with k=11 and total degree seven:
output weight is r+3/2 and the target maximum is 7/2. Thus r>=3
vanishes, and all r=2 determining coordinates suffice on the
punctured null cone. This is neither an unsaturated-origin claim nor
an off-shell formulation. Theta20 through theta14 still require work.

## Resolution

The eight-prime reconstruction and bounded modular verification resolve
the coefficient-height issue. The independent frozen check and the full
determining sector pass. Full memcheck, synccheck, and exact ordinary
replays also pass. See `adynkra-11d-theta21-two-derivative-fermion-20260912.md`
for the frozen formula and deterministic arithmetic bound. Both helper
exports now pass local manifest audits after successful retrieval.
