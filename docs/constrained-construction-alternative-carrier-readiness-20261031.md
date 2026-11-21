# Readiness of two saved alternatives to the rank-120 image carrier

Date: 2026-10-31. Exact input audit. No new GPU calculation is claimed.

## Decision

Neither saved alternative presently supplies a **new off-shell** intrinsic image-fiber splitting job:

| Carrier | Actual status | Low-type test decision |
| --- | --- | --- |
| Older scalar `C_old/F_C` | Complete **on-shell** physical curvature quotient over the null-cone ring | Its generic nonzero-null fiber is already the simple `44+84|128` module. There is no larger incoming odd-`16` extension block to compute. |
| Gamma-traceless 320 semi-prepotential | Target projector and partial curvature slices exist, but complete physical `F` and target gauge `K` do not | No typed intrinsic image/gauge quotient exists yet from which to extract a scalar or incoming odd-`16` block. |

The two objects must not be identified with each other or with the newer two-constraint rank-120 image lattice merely because all are discussed in connection with eleven-dimensional supergravity.

## 1. Older `C_old/F_C`: enough maps, already on shell

The older construction works over `R=k[p_0,...,p_10]/(p^2)`. Its constrained source is described in the saved origin audit as `C_old=Ann_U(J^15)=(J^2 :_U m^152)`. The polynomial map `F_C:C_old -> R^5115` has a constructed gauge kernel and a finite constrained gauge-parameter map `K_src` with `im K_src=ker F_C`. The complete polynomial-generation theorem identifies its image with the global physical curvature module:

```
C_old / ker F_C  ~=  im F_C  =  Pbar.
```

The three minimal curvature generator spaces have dimensions 330, 1408 and 1144 and generate every degree. At each nonzero null momentum, the physical fiber is `S=(44+84|128)`, total dimension 256. The active rank-16 Clifford action is the full `Mat_256` on that fiber, and the radical charges act trivially. Hence its active-Morita multiplicity space has dimension one. There is no second odd-`16` incoming channel of the rank-120 image-sheaf kind. The only even endomorphism commuting with the physical supercharges on the generic fiber is scalar, and the global polynomial commutant is the null-cone ring `R`.

Thus an exact low-type test is already completed in this category: the scalar multiplicity is one, the radical incoming block is zero because the radical acts trivially on the whole physical module, and the physical fiber is simple. Repeating it numerically would not produce a new off-shell or source-splitting result. The generic **nonnull** fiber is absent because `p^2=0` is imposed in the coefficient ring. This is a physical on-shell quotient, not a finite off-shell parent with independent auxiliary classes. Its image is not the intrinsic special fiber of the rank-120 `Fhat` lattice.

The existing source-to-physical sequence is nonsplit as a supersymmetry sequence, even away from the cone origin. That statement concerns splitting the source by its kernel; it is compatible with the simplicity of the target `Pbar`. It does not supply an off-shell scalar-superfield direct summand.

## 2. The 320 semi-prepotential: the carrier is not typed yet

The exact `P_320` removes the 32-dimensional gamma trace from the 352-dimensional vector-spinor ambient space. The six source-gauge maps `G_q` and 77 canonical response columns exist. Some `X_[2]` and `X_[5]` curvature slices have been computed. These are not a complete target complex.

For this route the desired objects have types

```
K : Xi_target -> Hhat_320,
F : Hhat_320 -> E_complete,
F K = 0,
U_target = Hhat_320 / im K
```

with a separate source map `G_q:Lambda_q -> Psi_source`. The printed gamma-trace redundancy has zero image after `P_320`, so it cannot stand in for a nonzero physical `K`. The saved 77 incidence blocks are not a validated routing of the 77 response columns into a physical target quotient. Without the target parameter representation, exact `K`, complete `F`, and their coefficientwise `F K=0` certificate, there is no defined `U_target` and no intrinsic image lattice whose generic-null low-type scalar or incoming spinor block can be tested. A raw 320 field count is not a supercharge-equivariant carrier or a curvature map.

The smallest honest future calculation here is to finish one **complete** physical `F` and derive or source-bind `K`, then prove `F K=0` and supercharge descent before forming any low-type quotient block. A partial `X_[2]`/`X_[5]` slice cannot certify a complete kernel; using it as `K` would risk mistaking an omitted equation for gauge symmetry.

## 3. Formal no-go for reusing the current two-constraint image

The new [quotient audit](constrained-construction-next-carrier-quotient-no-go-20261031.md) proves `Hom(N_sigma/G,S)=0` for **every** equivariant quotient of the current two-constraint intrinsic image fiber `N_sigma`, because `Hom(N_sigma,S)=0` and precomposition with the quotient map is injective. The older physical quotient cannot be declared equal to such a quotient: it uses a different source, different curvature map and the mass-shell ring. The 320 route cannot be declared equal either: its physical `F` and `K` are not yet bound. Such identifications require explicit commuting comparison maps, not matching representation dimensions.

## Input references

- `docs/adynkra-11d-physical-polynomial-generation-20260912.md`: `im F_C=Pbar`, all-degree generator completeness and physical fiber content.
- `docs/adynkra-11d-physical-quotient-global-scope-20260912.md`: `End_A(Pbar)=R`, saturated irreducibility and source-to-target nonsplitting.
- `docs/constrained-construction-global-superspin-origin-presentation-prerequisite-20260913.md`: exact distinction between `C_old/F_C` and the newer rank-120 two-constraint image.
- `docs/adynkra-11d-physical-k-target-quotient-20260824.md`: typed `F/K` gate for the 320 semi-prepotential and the fail-closed status of physical `K`.
- `docs/adynkra-11d-roadmap-to-irreducibility-2026-08-30.md`: complete physical `F`, target `K`, quotient and 77-column promotion conditions.
