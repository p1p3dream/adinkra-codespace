# Theta 24 exact homogeneous channel inventory

September 12, 2026.

## Class and method

The source is Lambda^8 S, dimension 10,518,300. Count Lorentz-equivariant
homogeneous polynomial maps into the four-form and Weyl targets with
zero, one, and two symmetric traceless derivative indices. The respective
momentum degrees are 3+d and 4+d. Work modulo p squared, not modulo
arbitrary identities or a guessed finite regularity bound.

The GPU enumerates the source exterior character and symmetric momentum
characters through degree six, then applies all 3,840 signed B5 Weyl
elements. It checks dimensions, simple-Weyl reflections, and nonnegative
multiplicities. The Weyl target character is
Sym^2(Lambda^2 V) - Lambda^4 V - Sym^2 V, dimension 1,144.
The degree-two derivative character is Sym^2 V - 1.

For each target irrep the null-cone count is its degree-q multiplicity
minus its degree-(q-2) multiplicity. Multiplication by p squared is
injective before quotienting, and taking equivariant Hom is exact for
these characteristic-zero finite-dimensional representations.

## Results

| Target family | d=0 | d=1 | d=2 |
|---|---:|---:|---:|
| Four-form | 3 | 13 | 16 |
| Weyl | 5 | 12 | 16 |

The Weyl Cartan sector at d=1 has dimension 7,150 and highest weight
[1,2,0,0,0]. Its count is 18 - 12 = 6. At d=2 the Cartan sector has
dimension 28,798, weight [2,2,0,0,0], and count 26 - 19 = 7.
Omitting the trace subtraction is detected by both controls.

Character counts bound the dimension of the specified operator class.
They do not by themselves prove that a constructed list spans it.
The accompanying one-derivative obstruction supplies the rank-six
lower bound needed to establish completeness in that Cartan sector.

## Receipts and scope

`results/scalar_theta24_character_inventory_v1/report.json` records
full memcheck, full solver racecheck, and byte-identical ordinary
replays. `retrieval_audit.json`, when generated, records local integrity.
The binary payload header is TH24CHR1.

This is a finite homogeneous inventory, not a theorem about arbitrary
parents, arbitrary derivative orders, or full off-shell irreducibility.
