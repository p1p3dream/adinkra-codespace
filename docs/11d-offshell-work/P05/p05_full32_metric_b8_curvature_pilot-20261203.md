# One genuine Weyl column completes the (B_8) top chart

**Result.** A single genuine Weyl (B_8) pairing at ((4,0,0,0,0)), left copy 0 and right copy 0, gives (Lc=6335mod 65521). The combined square of 42 genuine (B_8) columns has determinant **8949** at the good prime. The allowed (B_8) top map is therefore surjective on the pinned 42-coordinate chart in characteristic zero, and the corrected residual has an exact preimage on that chart. This certificate uses neither (A_6), the residual as an input column, nor proxy controls.

## The Weyl polarization of the pinned source plane

In the literal vector frame (eta=mathrm{diag}(-1,1,ldots,1)), use (k=(1,1,0,ldots,0)) and (2ell=(-1,1,0,ldots,0)), with (kcdotell=1). Their two null slashes have the opposite eigenweights under commutation with the actual doubled boost (Gamma_0Gamma_1). Thus the longitudinal projector is (kotimesell^lat+ellotimes k^lat). Let (g_L) and (g_T) be the longitudinal and transverse metric tensors of this split. Define
[
 K(g,h)_{ijkl}=g_{ik}h_{jl}-g_{il}h_{jk}.
]
The unit longitudinal curvature (K(g_L,g_L)) has Ricci tensor (g_L) and scalar curvature 2. Its Weyl projection in eleven dimensions, multiplied by 45 to make the transverse sectional coefficient (+1), is
[
 U=36K(g_L,g_L)-4igl(K(g_L,g_T)+K(g_T,g_L)igr)+K(g_T,g_T).
]
The checker verifies both pair skews, pair exchange, Bianchi, zero Ricci, and invariance under all 36 compact rotations and the boost on the raw arrays over the integers. The literal raw sectional entries (U_{0101},U_{0202},U_{1212},U_{2323}) are ((-36,4,-4,1)). Both the raw Weyl projection and its adapted coefficient map are checked. The normalized outer symmetric-square basis is used on exterior vector pairs, so the exterior signs and off-diagonal factors are distinct.

## Literal pair and holdout

The genuine right module is (Gamma_3otimes Sotimes mathrm{Weyl}(V)). The character uses (mathrm{Sym}^2(Lambda^2 V)-Lambda^4V-mathrm{Sym}^2 V) for the curvature factor, with dimension 1144. The common-weight inventory gives 483 pairings, not a top rank. In the literal highest solve the pure-spinor trace, curvature Bianchi map and Ricci map are imposed separately. The ((4,0,0,0,0)) pair has one highest copy on each side. It has the cheapest abstract word preflight among the tested eligible candidates: 34 planning terms and 11 word nodes to the three supported chart weights.

The raw highest slices have sizes 222 and 5152, ranks 221 and 5151, and unit minors 65393 and 39070. The read carries the full mixed-boost Weyl tensor until the last boost crossing, then contracts the fixed polarization at boost four. Full highest normalization is retained. An independent raw, untransported chart read on row 9 agrees with its transported value **17871**. This was one holdout component, not a replay of an archived chart column. The pilot and holdout took 4.64 s, at 207,683,584 bytes peak RSS, within all existing caps.

## Exact promotion

The preceding one-row quotient (L=27739Q_0+Q_1) from the [rank-41 frontier](p05_full32_metric_b8_two_form_promote-20261203.md) annihilates the prior genuine-only chart modulo 65521 and gives (Lr=26963). The new Weyl column gives the nonzero residue (Lc=6335).

The [receipt](p05_full32_metric_b8_curvature_pilot-20261203.json) binds the actual square in the natural chart row order, with seven scalar, 31 symmetric-traceless, three two-form, and one Weyl generator IDs. Its columns are pivot-normalized genuine characteristic-zero lifts at the selected Gaussian prime. The character ceilings and unit highest, projection, and Gram pivots bind these lifts; the determinant 8949 does not rely on extrapolating a residue dependence. No finite-family proxy column or (r) is in this square.

Let (M) be this square over (mathbb Q(i)) and let (B_{8,j}) be its normalized primitives. The exact top preimage is (sum_j (M^{-1}r)_j B_{8,j}). The receipt also checks its residue coefficients on all 42 rows. The statement is for the pinned top chart only; it does not assert a complete Lorentz descent, off-shell closure, or solution of additional coupled equations.

[Checker](../../../scripts/offshell11/p05_full32_metric_b8_curvature_pilot.py).
