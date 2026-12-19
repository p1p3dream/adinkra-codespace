# Standalone 117: constructing a common frame at zero momentum

**Decision.** The original generically injective gauge arrow cannot have *both* finite free parameter and field modules in a common frame through the origin with the documented matched field quotient E. This is a construction obstruction for that presentation, not another archive search, a physical irreducibility test, or a nonexistence theorem for every presentation. A coherent, generally nonfree replacement can be constructed explicitly. Its raw action is not identified with the original one.

Write A for the regular eleven-variable ambient local ring, k for its vertex residue field, and D:E→S for the prolonged matched equation symbol.

## Why the requested free construction fails

Selection takes the inverse image of the selected quotient under the field quotient map and leaves the incoming gauge parameters intact. On the generic chart the incoming differential is injective: its relative diagonal normal factors are nonzero, and on the ideal part I¹=0 and generic H²(I)=0. The [independent audit](free-pair-obstruction.md) checks the latter from the ordinary and Cartan sequence.

An incoming arrow g:P₂→P₃ between finite free modules over A with that generic injectivity has zero kernel: A is a domain and P₂ is torsion free. Its cokernel Q therefore has projective dimension at most one. The actual E has projective dimension **nine**. Indeed the nonzero W/C=H¹ₘ(C) injects into H²ₘ(E) via 0→E→S→C→0; reflexivity supplies depth at least two, so depth(E)=2. This contradicts Q=E, and even agreement only on the entire puncture would force Q=E by depth and reflexive extension. Merely changing entries of a free, generically injective matrix cannot fix the discrepancy.

There is a second, pre-vertex warning. Under the archived direct prescription, evaluating the forward edge and reversing it by reapplying the same rule does not give identity on the raw relative parameters. [Explicit overlap test](raw-descent.md). This does not invalidate quotient descent, the separately supplied inverse of a chosen edge, or every possible change of raw transitions.

## What can actually be constructed

On each punctured chart one has its true local gauge injection and quotient onto E. Split that local sequence and replace the raw transitions by the strict quotient transitions on E and constant ones on a gauge module P. The resulting coherent vertex model, as actual module maps, is
```
                P → P⊕E → S
                g ↦ (g,0),     (g,e) ↦ D(e).
```
Its gauge cokernel is E, by projection, before **and** after tensoring with k. Its vertex H³ is exactly ker(D⊗k). The field module is not free; these are not new numeric matrices for D or a verification of the originally prescribed ambient raw action. With a separate ambient equation embedding j:S→L the same construction gives ker(jₖDₖ), with exact excess im(Dₖ)∩ker(jₖ). Saturation of j before reduction is not enough. See [comparison criteria](comparison-criteria.md).

A redundant all-free incoming alternative necessarily changes the parameter presentation. For any free presentation P₁→P₀→E→0 its kernel K₂ satisfies pd(K₂)=7 by two dimension shifts. As a second syzygy it is reflexive; over this regular local UFD a rank-one reflexive module would be free. Thus K₂ has generic rank at least two, not a relation subspace appearing only at the vertex. A full free resolution needs length nine. Its final free term has rank at least 244,838 by Tor₁₀(C,k)↪Tor₉(E,k) from pd(S)≤9. These are necessary constraints on a repair, not counts of physical states. The bounds use the [sealed ambient Tor table](../p05_117_origin_derived_20261209/README.md).

## Next work item: the actual entries of D at zero

The 13 earlier stencils are abstract highest relations, **not** 13 already evaluated lifts into S. For each, form its lifted relation y∈Y=D(E) and test y∈mY. A nonzero residue gives exactly that irreducible summand of the intrinsic kernel. No complete raw action is needed for this intrinsic test. Neither chart agreement modulo gauge nor the domain dimension of Tor determines the answer.

* [Embedded symbol recipe](embedded-symbol.md): generic selected-copy annihilator and null ordinary readout in one ambient coefficient convention. The 23-direction orbit interpolation chart has a nonzero Jacobian minor of −64. This supplies the interpolation chart, not full T,Z matrices.
* [Covariant reduction and exact incidence table](covariant/README.md): instead of resolving the full ambient module, solve coordinate multiplication against the complete allowed types. The 13 tests reduce to 44 shared source types and harmonic degree at most 16, with invariant-normal powers retained. Forty types still require selected equation membership, but have no separate null quotient constraint. Four distinct types require that additional read. [Independent audit](covariant/routes-audit.md).
* Positive gate: the same coefficient conventions must bind generic S-membership, the reduction S→C, normalized lifts of the three generator types, and the full multiplication equations. Only then is a nonzero relation or an exact division in mY admissible. For the original raw common-frame question one additionally needs a marked replacement (including the actual outgoing target) and its comparison with the original raw action.

The prepared exact checker was exercised on a **new control**, not a selected read. For the two equation targets in the comparison note, add the split incoming gauge g↦(0,0,g). Both controls have gauge quotient A² and the identical intrinsic D=diag(1,δ); using the identity target or composing its first coordinate with the radial vector gives H³ dimensions 1 and 2 respectively at zero. [Inputs and results](receipts). No earlier threshold, wave or physical calculation was repeated.

The matched length remains **329,273**; ordinary H³ at the origin remains **583**; the nonzero-null physical wave has **256** states. The literal selected raw spectrum at the origin has not been assigned a dimension.

### Coefficient construction actually completed

The common gravitational quartic frame is now [explicit](quartic/README.md): 46,618 standard coordinates with signed straightening equations. In this frame we recovered [the whole four-coordinate Segre-face restriction](face/README.md) of the archived selected seed, not just a dimension: 40,664 nonzero entries give individual ambient standard coefficients. A separate chart jet recovers two transverse coefficients. These improve the interpolation stage in the embedded-symbol recipe. Restriction to this face still loses directions, so these data alone cannot evaluate a residue of a first relation in Y/mY.

A signed, finite [sampling plan](face/interpolation-plan.json) replaces the dense-grid proposal for the 15 compact weights of the archived nonzero seed labels. The 15 unisolvent systems share 246 candidate chart points; each has a determinant nonzero modulo 65,521, and therefore is invertible over the rationals. This bounds the interpolation of those component polynomials only, not all cost of the actual selected symbol or of the vertex test.

One global output coefficient function (not just its face restriction) is now complete. For the archived (normal power 0, radical λ degree 0, right mask 191, exterior mask 46879) pivot it is
`a x24² (x24 x31 − x25 x30 + x26 x29 − x27 x28)`,
where a is the exact rational archived pivot. The five-dimensional interpolation determinant is −1; three held-out word evaluations agree. [Actual signed transports and invariant control](pivot-polynomial/README.md). An [independent comparison checker](check/src/main.rs) reproduced the determinant by cofactor expansion and substituted all eight rational values. The [scope receipt](receipts/decision.json) leaves the selected raw vertex dimension unset.
