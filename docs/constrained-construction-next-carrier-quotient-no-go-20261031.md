# Why the current constrained image cannot be fixed by another gauge quotient

Date: 2026-10-31. Exact category audit. No GPU calculation is claimed.

## The current modules

At the split generic-null DVR, let `I=F(U_O)` be the full rank-120 image and `I_sigma=F(C_sigma)` for either existing two-constraint source branch. Write `N=I/sI` and `N_sigma=I_sigma/sI_sigma`. The prior proofs establish:

1. `Hom_(null-SUSY,Spin9)(N,S)=0` for the physical `S=(44+84|128)`. This is the full-image head obstruction.
2. The constraints defining `C_sigma` vanish on the complete Morita `Spin(9)` types `1`, `16` and `9`; therefore `N_sigma` has the same integral scalar and odd-`16` incoming-radical block as `N`. The [nonsplitting proof](constrained-construction-two-constraint-image-nonsplit-socle-proof-20261031.md) deduces `Hom(N_sigma,S)=0` while `S` embeds as a socle.

These statements apply to both sign branches. They are generic-null intrinsic-image statements, not pointwise-image or origin statements.

## Quotient heredity is a complete obstruction for this carrier

Let `G` be **any** null-supertranslation- and `Spin(9)`-stable submodule of `N_sigma`. A gauge quotient of the current fiber has the form `N_sigma/G`. For every target module `S`, composition with the quotient map is injective:

```
Hom(N_sigma/G,S) -> Hom(N_sigma,S).
```

The right side is zero for the physical `S`, so the left side is zero. Consequently **no further equivariant gauge quotient of this same constrained image fiber can acquire a physical head**. In particular, a quotient cannot turn its embedded physical socle into a direct summand. This does not depend on the number, differential order or representation type of proposed gauge generators. It is a functorial consequence of the already proved head obstruction.

The same argument applies to `N=I/sI`. It does not apply to a genuinely different source submodule, image lattice, parent field space or a complex with new maps that is not a quotient of `N_sigma`.

## What a new source restriction must change

A different source `C' subset U_O` would yield `N'=F(C')/sF(C')`. To evade the transferred obstruction while retaining the known physical scalar, it is **necessary** that the induced map `N' -> N` fail to be an isomorphism on at least one of the two odd-`16` incoming-radical directions, or that its scalar line be a different embedded line. If `C'` still contains all complete source `1` and `16` isotypics, the proof of the previous note repeats verbatim and the physical head remains absent. Merely adding a scalar constraint whose image has no `1` or `16` type cannot help.

This is only a necessary condition. Removing a spinor direction by a proposed constraint may also remove the desired scalar or break supercharge descent. A valid replacement must explicitly provide:

```
C' = ker T' subset U_O,       T' Q = H T',
I' = F(C'),                 N'=I'/sI',
```

with a finite polynomial presentation of `T'`, the relation-preservation witness `H`, generic rank/support, a nonzero physical scalar class in `N'`, and the complete incoming odd-`16` and null-rotation tests on the **intrinsic** fiber. None of the existing `M_sigma,N_old` source operators meets the necessary low-type change. The available highest-weight inventory is not itself such an operator.

## A tempting null-only constraint is not an off-shell replacement

One can formally restrict `N_sigma` to the common kernel of the 16 radical supercharges, and then to the kernel of the nine corrected null rotations. This retains the known physical socle and removes incoming radical action by construction. It is stable under the null superalgebra. But it is defined **only after imposing `s=0`** and therefore has no nonnull generic fiber as a finite off-shell field module. Extending the radical equations as polynomial constraints on a torsion-free generic module would force a change of category and needs an independent support/descent proof. Calling this an off-shell auxiliary construction would hide the mass-shell restriction rather than solve it.

The other obvious candidate, `ker(Euler)/im(gauge)` on the component fields, also cannot serve as an off-shell answer: it inserts equations of motion into the relations. Its known physical irreducibility is an on-shell result.

## Compute decision

No large GPU splitting job is justified on the present candidates. Raw ordinary scalar and irreducible-seed polynomial-local projectors are already excluded; the degree-14 `01002` six/ten-arrow diagrams are already computed; the current two-constraint image has the nonsplitting obstruction above; and further quotienting it cannot change its physical head. A new exact run becomes meaningful only after a **different** source/parent/gauge carrier is supplied with the polynomial operator data and descent witnesses listed above. The smallest first screen is the complete low-type `1` and odd-`16` source/image block over the generic-null DVR, not the 7,864,320-dimensional full image matrix.

The [one-derivative generic-kernel theorem](direct-splitting-scalar-one-derivative-arbitrary-target-generic-kernel-theorem-20261031.md) excludes another proposed carrier: for one ordinary scalar source, every nonzero equivariant polynomial map from its single spinor-derivative jet to **any finite fixed covariant target** is generically injective. Imposing it as a full superfield equation makes the source zero over the unrestricted polynomial momentum ring. A pointwise 16-dimensional kernel on the null cone or a fixed mass shell does not supply an off-shell source module. The older homogeneous quadratic and cubic scalar-constraint screens are in `adynkra-11d-quadratic-scalar-constraint-proof-20260913.md`, `adynkra-11d-scalar-quartic-inventory-preflight-20260913.md`, and `adynkra-11d-cubic-spinor-constraint-classification-20260913.md`; their categories and field-content gates remain distinct from this one-derivative theorem. A coupled parent, derivative-dressed target, or genuinely different source module still needs an explicit low-type test.
