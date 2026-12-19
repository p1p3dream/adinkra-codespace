# Ordinary lower spinors do not remove the constant-injection obstruction

September 13, 2026. Complete bounded linear relaxation.

## Essential scope

Auxiliary inputs are independent/free over R=k[p], with closure required
on all inputs. This is not automatically a necessary condition for a
constrained or nonfree derivative-image source module. See
`constrained-construction-free-auxiliary-scope-addendum-20260913.md`.

Keep the original old-gravitino columns b in the lower bosonic laws and
the original gauge quotient, but allow any number of additional ordinary
spinors of engineering dimension 1/2. The new columns can affect only
trace h and A3, through dh and dA. The tested equation independently
relaxes their products with each form-to-spinor map, so it contains every
actual shared-coupling choice in this architecture.

## Exact result

In column order (L1,L2,dh*e,dA*e), the only allowed injection into the
old gravitino is L1. Every L2 coefficient vanishes in the complete kernel.
At p=0 omit L2 and use order (L1,dh*e,dA*e).

| Form degree | Columns | Exact rank | Kernel dimension |
| --- | ---: | ---: | ---: |
| 0 | 3 | 0 | 3 |
| 1 | 4 | 3 | 1 |
| 2 | 4 | 3 | 1 |
| 3 | 4 | 2 | 2 |
| 4 | 4 | 2 | 2 |
| 5 | 4 | 3 | 1 |

For p=1,2,5 the normalized kernel is

```
(1,0,-2,3).
```

For p=3,4 it is spanned by

```
(1,0,0,3),  (0,0,1,0).
```

Here dh*e itself is zero, so the latter vector is a harmless freedom in
that product. At p=0 all three columns vanish. These facts agree with the
analytic identities S(b_h,L1)=2S(dh,e), S(b_A,L1)=-3S(dA,e).

## Why this covers arbitrary additional ordinary spinors

The only original boson irreps in S tensor S are the scalar trace and
three-form. Therefore dh and dA span all new ordinary-spinor columns
into the original bosons. Each form appears once in S tensor S, so its
constant map to a new spinor is unique up to scale. Allowing dh and dA
products independently for each form drops shared-coupling constraints,
so it is an overapproximation, not an artificially restrictive choice.

Hooks are absent from S tensor S. They cannot map into a new ordinary
spinor in these constant laws, so their previously certified strict
compatibility exclusions are unaffected. The complete X_can decomposition
therefore leaves only the Gamma_a M class of old-gravitino injections.

At any fixed charge, all such images are contained in

```
{ psi_a=Gamma_a chi : chi in S },
```

of dimension at most 32. Arbitrarily many ordinary spinor or auxiliary
copies do not enlarge that common image.

## Bounded rank contradiction

The producer tests the fixed original b and the stated relaxed columns;
f does not occur in its coefficient calculation. The following analytic
extension does not require f to remain its original value.

At a timelike momentum retain the same original quotient dimensions
B0=175 and F0=320, with no additional dimension-zero bosonic paths into
old F0. Choose a nonisotropic charge q with beta nonzero. Then

```
rank(f_q b_q) <= 175,
rank(l_q m_q) <= 32,
rank(f_q b_q+l_q m_q) <= 207 < 320.
```

Consequently f_q b_q+l_q m_q cannot equal beta I_320, even if the old
boson-to-gravitino map f is changed. Additional ordinary fermion columns
do not supply another direct two-step old-fermion path; those paths pass
through bosons. The earlier original-law rank-145 defect is the sharper
special case of this elementary rank obstruction.

This excludes only the independent/free, constant-injection architecture
with the retained old b columns and gauge quotient, ordinary-spinor lower
extensions, and no additional dimension-zero bosonic paths. It leaves
open lower tensor-spinors, changed old b columns, extra lower bosons,
derivative-dependent injections, nonfree constrained auxiliary modules,
and changed gauge structures. It is not an unrestricted no-go.

## Failed selection retained, corrected certificate verified

v1 failed closed at p=4: its 4096-row fit selected rank one, and one
candidate relation failed 42240 full entries. The family retains its
input bindings, run log and producer log. No result was promoted from it.

v2 uses the two already certified form-minor rows as deterministic fit
anchors, in addition to the sample. The resulting exact integer minors
are 1,48,48,-24,24,48 in degree order. Cramer's-rule kernel vectors have
independent free coordinates and were exhaustively checked on all full
bosonic and charge coordinates. Thus samples are not used as rank upper
bounds. All independent dense product checks also pass.

Both-host seal:
`results/constrained_construction_boson_spinor_relax_v2/sealed_report.json`

SHA256:
`fc9e89dd182d67478415f5b5da4bed120b965c2bdc22dd06843641d648f41a9b`

Modes: normal 1.982s, memcheck 23.125s, synccheck 2.072s, replay 1.897s.
All four reports and payloads agree. All 26 input/artifact bindings were
verified after retrieval. The failed v1 logs were also retrieved.

## Next source-motivated representation, not another copy tower

The next change must enlarge the old-gravitino image beyond Gamma_a S
or change another explicit premise. A gamma-traceless two-form-spinor
of dimension 1408 is a concrete lower-fermion candidate from the scalar
inventory. It can alter A3 laws, whereas ordinary spinors could not
cancel the relevant L2 channels. Its actual invariant maps and their
compatibility must be tested before treating this as a construction.
No claim about that candidate is part of this receipt.
