# The 991 auxiliary seed repairs the pinned original fermion block

September 13, 2026. Positive necessary block identity.

**Next-gate outcome:** the mixed chi<-psi equation fails for every
remaining m solution with these frozen laws. See
`constrained-construction-mixed991-obstruction-result-20260913.md`.
The positive FF/BX identities below remain valid but are not a completion.

## Result

The thirteen-column degree-one curl system has exact coefficient and
augmented rank 11. Its particular solution and both independent kernel
relations pass every required matrix entry. Together with the already
certified lower 1408 and ordinary-spinor couplings, this solves both

```
B0 <- X:  S(b,l)+S(D,E)=0,
psi <- psi: S(f,b)+S(l,m)=w I_psi modulo old gauge.
```

The failed 496 seed has been enlarged by genuinely nonproportional L1
copies. This result does not restore the discarded copy/Z construction.
It also does not close the mixed/new blocks or prove irreducibility.

## Fixed field and coupling choices

Use X=scalar+two three-forms+two four-forms, dimension 991, with

```
l0=L1,
l3,mixed=6L1+5L2,        l3,pure=L1,
l4,mixed=33L1-75L2,      l4,pure=L1.
```

The lower chi1408 receives -E90_3 from the mixed three-form and +E90_4
from the mixed four-form. The lower ordinary spinor zeta32 receives
+3 Gamma^I X_I from each pure form copy and enters A3 through
bar(e_alpha) Gamma_abc zeta. Both lower fermions have dimension 1/2.

These exact shared couplings preserve the original bosonic compatibility
separately on every X input. They do not assert a simultaneous scalar-U
source embedding or specify all transformations of chi,zeta.

## Explicit m

Use the frozen curl channels (T_minus,T_zero,T_plus), with fully
antisymmetric gamma words and ordered form components. The scalar has
only T_plus. The following table gives 600m:

| Auxiliary output | T_minus | T_zero | T_plus |
| --- | ---: | ---: | ---: |
| scalar | absent | absent | 51 |
| mixed three-form | -45 | -15 | -15 |
| pure three-form | 282 | 114 | 123 |
| mixed four-form | 3 | -1 | 1 |
| pure four-form | -23 | 0 | 0 |

The integer target in the producer was six times the physical defect.
Its exported particular vector has denominator 100. Thus the denominator
600 above is essential, not a cosmetic normalization change.

In the same thirteen-column order, the homogeneous kernel is spanned by

```
K0=(-6,0,0,0,6,-1,-1,0,0,0,1,1,0),
K1=(-9,0,0,0,-5,2,0,0,0,0,-2,0,1).
```

Any rational multiple of either may be added to m without changing the
old-fermion identity. Both vanish on the mixed three-/four-form outputs.
Their only support is the scalar and pure-L1 copies.

## Global polynomial scope of the old-fermion identity

The device checks every ordered charge pair and every entry of the
320-dimensional ordinary gravitino gauge quotient at p=(1,0,...,0).
This is not the Lorentz gamma-traceless 320. All displayed maps have
covariant full-potential formulas, and m kills ordinary gravitino gauge
because it factors through the curl. The old b/f gauge relations are
those already pinned by the component complex.

The full-potential difference is pure gauge at the timelike representative.
Wedge its free vector index with p; covariance and scaling transport the
zero to an open timelike cone. The resulting polynomial is identically
zero. Degreewise Koszul exactness then supplies an ambient polynomial
old-gauge remainder. No inverse p0 or p^2 is introduced. This analytic
extension is separate from the exact timelike device check.

## Remaining equations and the next small diagnostic

Let eta=(chi,zeta), with D and E the shared fixed lower maps. With old
b,f and the new l,m fixed, the remaining unknown degree-one maps are
s:B0->eta and n:eta->X. The unresolved blocks are

```
BB:      S(b,f)+S(D,s)-wI_B,
XB:      S(m,f)+S(n,s),
XX:      S(m,l)+S(n,E)-wI_X,
psi eta: S(f,D)+S(l,n),
eta psi: S(s,b)+S(E,m),
eta eta: S(s,D)+S(E,n)-wI_eta.
```

The previous old-gauge remainders remain part of their interpretation.
A compact necessary test for eta<-psi is possible before any large solve:
at a nonisotropic charge q, restrict E_q m_q to ker b_q. On that subspace
s_q b_q is zero for every choice of s. For the chi component, the result
is independent of both remaining m kernel directions, because E_chi is
zero on their scalar/pure-copy support. That separate test has now been performed and is negative; it is not
part of this positive FF receipt.

At the timelike original gauge quotient the provisional fields have
1166 bosonic and 1760 fermionic coordinates. They are not a full closed
off-shell module; more fields or a changed architecture remain necessary.

## Source/freeness boundary

The source inventory has the appropriate numbers of bare theta18 forms
and lower theta17 spinor representations, but inventory and highest-vector
embeddings are not a common supercharge/source join. Independent physical
copy choices, gauge compatibility and auxiliary elimination remain open.

Strict constant-fiber exclusions from previous gates require independent
free auxiliary inputs over R=k[p]. They do not automatically apply to
constrained derivative-image sources. The positive identities here are
valid on arbitrary auxiliary inputs and therefore remain valid on a
submodule, but they do not construct that submodule's missing laws.

## Receipts

Complete relation checks: 314572800 entries, zero failures. This includes
the particular solution and both homogeneous relations.
Independent int64 dots: 458752, zero failures, covering the old target
and all thirteen new products. Exact coefficient/augmented minors agree
at all three pinned primes.

Both-host seal:
`results/constrained_construction_curl991_v1/sealed_report.json`

SHA256:
`202c182aaa46fd8adce8ad474e405e0a3b61f0769b05712f783e42bc2166586f`

Modes: normal 0.501s, memcheck 2.998s, synccheck 1.993s, replay 0.456s.
All four reports and payloads agree. All 28 input/artifact bindings were
verified after retrieval. No new source compatibility or full extension
claim is included in this receipt.
