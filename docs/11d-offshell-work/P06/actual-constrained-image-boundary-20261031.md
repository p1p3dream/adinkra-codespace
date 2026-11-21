# P06 audit of the saved two-constraint rank-120 image

Date: 2026-10-31. This is the most concrete saved full-32 constrained candidate. It passes the generic Clifford-size gate but is **not** a complete P06 auxiliary family or a physical off-shell formulation.

## Exact proposed carrier

Over `T=Q[p_0,...,p_10]`, let `U_T` be the ordinary scalar superfield with `2^32` component basis states. For either sign branch use the saved polynomial operators

```text
C_sigma = ker M_sigma intersect ker N_old
I_sigma = Fhat120(C_sigma)
```

The sealed constraints have doubled engineering degrees 30 and 48; `Fhat120` has degree 32. These operators are actual `D`-polynomials, not representation-only candidates. They commute with the ordinary full-32 supercharges, so `C_sigma` and `I_sigma` inherit strict supertranslation closure. Pointwise Majorana reality of each branch is addressed in `docs/constrained-construction-actual-two-constraint-real-descent-20260913.md`; that is not the completed P00 Fourier/action bridge.

The saved generic ranks are

```text
rank C_sigma                4,206,821,376
rank ker(Fhat120|C_sigma)   4,198,957,056
rank I_sigma                    7,864,320 = 65,536 * 120
```

At generic non-null momentum an invertible odd charge balances parity, so `I_sigma` is `3,932,160|3,932,160 = 120*(32,768|32,768)`. The new machine receipt `actual-two-constraint-rank120-image-screen.json`, SHA-256 `79862283245bddc427eb4aafc9b4a199161c18448371539461e2aec20333aeb9`, recomputes the rank subtraction and full-32 parity divisibility. A one-unit kernel-rank mutation fails. These are exact arithmetic checks of imported rank theorems, not a replay of their GPU certificates.

## Contract field audit

| P06 field | Actual status |
| --- | --- |
| Ambient field and supercharges | Present: scalar `U_T`, explicit full-32 `Q` action and Lorentz-covariant `D` operator framework. |
| Constraints | Present as operators `M_sigma,N_old` with generic ranks and two branch choices. Their finite generator presentation is not exported. |
| Source-to-image map | Present as factorized `Fhat120`; generic image rank and `Fhat120^2=c(p^2)^8 Fhat120` are proved. |
| Generic size | Passes exactly as 120 graded Clifford blocks. |
| Image/gauge quotient | Only implicit: `I_sigma` is isomorphic to `C_sigma/(C_sigma intersect ker Fhat120)`. The kernel has a known generic rank, but no complete generators or relation matrix. The exact graph-kernel definition is not a finite presentation. |
| Lorentz/engineering inventory | Generic rank-120 `Spin(10)` type and the full scalar Fock inventory exist. No finite P06 list of image-module generators, relations, weights and repeated copies is certified. |
| Old component retention | Missing: no explicit injection, quotient or reconstruction between the original `175|320` field-level gauge classes and `I_sigma`. The older `9,920` gauge generators concern a different source and map and cannot be imported. |
| Allowed coupling family | Missing: no complete degree-bounded Hom basis for old-to-image, image-to-old, or modified old-old supercharge laws; no field-redefinition quotient or normalization branch solve. |
| Action and auxiliary mechanism | Missing: no quadratic action demonstrating algebraic elimination to the old equations and no complete physical-spectrum test. |

The exact graph block for `I_sigma` and the reason the older gauge complex cannot be substituted are spelled out in `docs/constrained-construction-global-superspin-origin-presentation-prerequisite-20260913.md`. This is a substantive operator-defined carrier, not an empty proposal, but the missing presentation and old-class bridge prevent P06 promotion.

## Cheapest exact disqualifier for a direct physical split

The generic-null intrinsic fiber `I_sigma/s I_sigma` contains an embedded physical `S=(44+84|128)` submodule. The newly audited `docs/constrained-construction-two-constraint-image-nonsplit-socle-proof-20261031.md` proves, for each sign branch,

```text
Hom_(null-SUSY,Spin9)(I_sigma/s I_sigma, S) = 0.
```

The proof transfers the full-image incoming radical obstruction through the complete scalar and odd-spinor isotypic **integral lattices**. Thus this saved carrier cannot yield the physical module by a direct invariant quotient or complementary projector at the generic null fiber. This is the cheapest exact route-specific exclusion; it needs no new GPU job.

It does **not** exclude an equation kernel, a further constrained subquotient, or a different action whose on-shell reduction exposes the embedded physical socle. Nor does it turn the generic-null result into a global polynomial or origin theorem. Those alternatives require new, explicit operator contracts.

## Decision

Do not call the rank-120 image a P06 family yet. It passes strict full-32 representation and size checks, but the direct-splitting extraction route is excluded and the component retention, finite presentation, allowed coupling bounds and auxiliary action remain unconstructed. The next useful deliverable is one explicit old-component-to-`I_sigma` chain map or an equation/gauge presentation that can be checked against the P04 defect. More rank scans of the existing image do not fill that gap.
