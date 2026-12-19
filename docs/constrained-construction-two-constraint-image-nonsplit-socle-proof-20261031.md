# Nonsplitting of the physical socle in the two-constraint image fiber

Date: 2026-10-31. Exact analytic consequence of earlier bounded results. No new GPU calculation is claimed.

## Statement and category

Work over the split generic-null DVR `O` of the prior image-sheaf analysis, with uniformizer `s=p^2` and residue field `k`. Let `U_O` be the ordinary scalar source, let `F` be the fixed rank-120 even source-image operator, and for either `sigma=+,-` set

```
C_sigma = ker M_sigma intersect ker N_old,
I       = F(U_O),
I_sigma = F(C_sigma).
```

The previous actual-source bridge constructs a physical `S=(44+84|128)` **submodule** of `I_sigma/s I_sigma`, with radical charges and null rotations acting trivially. The assertion proved here is different:

> This physical submodule has no invariant complement in `I_sigma/s I_sigma` under the null supertranslation algebra and `Spin(9)`. In fact, `I_sigma/s I_sigma` admits no quotient onto `S` in that category.

This is a generic-null special-fiber statement for the stated two-constraint source image. It is not a global polynomial assertion, an origin theorem, a full off-shell irreducibility theorem, or a claim about arbitrary constrained parents. A proper invariant physical submodule exists, so literal simplicity is false.

## Transfer lemma for the required isotypics

Use the constant split `Spin(9)` and active-`Cl_16` Morita reduction fixed in the rank-120 image-sheaf audit. Write `U_tau`, `I_tau` and `I_sigma,tau` for complete isotypic lattices of Morita type `tau`. The earlier actual-source bridge proves that both source constraints vanish **identically over `O`** on every complete ambient Morita `1`, `16` and `9` isotypic lattice. It does not merely find one favorable scalar vector. Hence

```
U_1 plus U_16 plus U_9  subset C_sigma.
```

The map `F` commutes with active supersymmetry and `Spin(9)`. Projection onto a fixed complete isotypic type commutes with `F`. Therefore each `I_tau=F(U_O)_tau` has a preimage in `U_tau`, and for `tau` in `{1,16,9}`,

```
I_sigma,tau = F(C_sigma)_tau = F(U_tau) = I_tau                 (1)
```

as **integral `O`-lattices**, not just after inverting `s`. The constant `Spin(9)` is reductive over the characteristic-zero coefficient DVR, so complete isotypic projections split over `O`; the bounded representation inventory identifies the finite types used here. Equation (1) does not assert `I_sigma=I` or injectivity of the full special-fiber inclusion. It gives exactly the low-type equality required below. In particular, reducing (1) modulo `s` identifies the scalar and spinor isotypics of the two intrinsic fibers.

## The incoming radical obstruction survives the constraints

Both `I` and `I_sigma` are free `O`-lattices of generic rank `7,864,320`. Their generic active-Morita `Spin(9)` character is `S tensor (84+36)`, so their special-fiber characters agree. The even scalar occurs once, in `84 tensor 84`. The odd spinor `16` occurs twice. Consequently an active-Clifford and `Spin(9)` equivariant map from either fiber to the physical `S`, if nonzero, is determined up to scale by its value on that unique even scalar line.

For a physical quotient, its scalar functional must kill every **incoming** radical-charge image from the two odd `16` channels. The full-image head theorem already proves

```
Hom_(null-SUSY,Spin9)(I/sI, S) = 0.
```

Equivalently, at least one of those two incoming reduced coefficients is nonzero. This theorem follows from the surjection `U_O -> I`, whose special fiber is a quotient of the null regular scalar module; that source has no physical `Spin(9)`-equivariant head. No numerical value for the two coefficients is needed.

By (1), the complete scalar and odd-`16` lattices of `I_sigma` and `I` are equal. Their radical actions are restrictions of the same ambient charge operators. Therefore the two incoming coefficients in `I_sigma/sI_sigma` are **identical** to those in `I/sI`, up to invertible changes of the same isotypic bases. At least one remains nonzero, so

```
Hom_(null-SUSY,Spin9)(I_sigma/sI_sigma, S) = 0.          (2)
```

This conclusion is already true before requiring the nine null rotations to act trivially on a quotient. Adding that requirement cannot create a quotient.

## Why this proves nonsplitting, and what it does not prove

The actual-source bridge supplies an injective physical map `j:S -> I_sigma/sI_sigma` for each sign branch. If its image had an invariant complement, projection along that complement followed by `j^{-1}` would give a nonzero quotient map `I_sigma/sI_sigma -> S`, contradicting (2). Thus the embedded physical submodule is a **nonsplit** constituent of this specified constrained image fiber.

The result does not identify the full extension class, all composition factors, an off-shell component multiplet, a physical field-equation map, or a local prepotential/gauge presentation. It does not transfer to the older pointwise image `im(F mod s)`, nor to the separate `C_old/F_C` construction without an explicit join. It also does not disprove a different constrained source whose constraints remove one or both incoming `16` channels, or a changed parent/gauge subquotient. A different construction can alter the head even if it retains a physical socle.

## Inputs and independently checkable boundary

- `docs/constrained-construction-physical-socle-actual-two-constraint-bridge-20260913.md`, sections 2-4: both constraints vanish on the full `1`, `16`, `9` isotypics and the physical socle lies in both actual source branches.
- `docs/constrained-construction-rank120-image-sheaf-audit-20260913.md`, sections 0-3: full-image head obstruction, generic image rank, unique scalar and two odd-`16` channels.
- `docs/constrained-construction-rank120-dvr-fiber-independent-audit-20260913.md`, section 6: the two-constraint image has the same generic rank and `Spin(9)` character as the full image, without asserting equality of their integral lattices.
- `docs/constrained-construction-rank120-head-socle-duality-audit-20260913.md`, section 1: independent head-obstruction proof and the warning against identifying the full image with its dual saturation.
- `docs/constrained-construction-outgoing-socle-projector-proof-20260913.md`: explicit outgoing radical and null-rotation preimages for the physical socle.

The only new inference is the exact isotypic-lattice equality (1) and its transfer of the previously proved incoming obstruction. A future independent machine check could extract the two incoming coefficients in the constrained lattice, but it is not required for (2) and must not be confused with a full splitting computation.
