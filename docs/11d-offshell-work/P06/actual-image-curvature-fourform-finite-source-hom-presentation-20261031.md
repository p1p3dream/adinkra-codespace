# Finite polynomial source-Hom presentation for the four-form parent

**Status.** Exact source-Hom generator bound, not yet a complete constrained-map or selector stopping theorem.

Let `V` be the 11-dimensional vector representation, `S` the 32-dimensional spinor, `A=Λ⁴V`, `s=p²`, and

`E_n = Hom_Spin(11)(C[p]⊗A, ΛⁿS)`.

Fischer decomposition gives `Sym^q V = ⊕_{k=0}^{⌊q/2⌋} s^k H^{q−2k}V`, with `H^m V` the traceless symmetric irrep. Therefore the full polynomial source-Hom module is free over `C[s]`:

`E = ⊕_{n=0}^{32} ⊕_{m≥0} C[s] ⊗ Hom_Spin(11)(H^mV⊗A, ΛⁿS)`.

Each generator has bidegree `(theta level n, primitive momentum degree m)` and source grade `g=n−2m`. Multiplication by `s` increases momentum degree by two and shifts `g` by `−4`.

## Exact finite bound

The weights of `S` have first orthogonal coordinate `±1/2`. Hence every irrep in `ΛⁿS` has first orthogonal highest coordinate at most `min(n,32−n)/2 ≤8`; the level-16 `80000` irrep attains eight. Every weight of `Λ⁴V` changes that coordinate by at most one. The tensor-product highest-weight rule therefore gives `λ₁≥m−1` for each constituent of `H^mV⊗Λ⁴V`. Thus `m≥10` cannot meet any target level.

An exact B5 character computation sharpens this by one degree. At `m=9`, the source irreps are `70010`, `80002`, `80100`, and `90010`, none present in any of the 33 target levels. The primitive degrees and generator counts are:

| harmonic m | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| generator count | 18 | 22 | 70 | 58 | 72 | 38 | 22 | 7 | 3 | 0 |

**Consequently `E` is a free `C[s]`-module of rank 310, generated at primitive momentum degrees at most eight.** Every polynomial Lorentz-equivariant four-form source map at any momentum degree is an `s`-multiple of these finite generators. The exact receipt is `actual-image-curvature-fourform-source-hom-exact-inventory.json`, SHA `1494cbc7b040a010103c2f2cb78d2599948c3cecf5de6dad32fa620d3d1893bb`. Independent character replay of the exact `m=9` zero and rank 310 is `actual-image-curvature-fourform-source-hom-exact-independent-audit.json`, SHA `1d7f5b6790b1da22e281041307ebfff8b5bbbd73abb9a282aae24ad0438bf096`. A separate analytic `m≤9` audit is `actual-image-curvature-fourform-source-hom-finite-bound-independent-audit.json`, SHA `9773ae15cb3f7fcfb2eeaa827b3560886a1aef42ad43ddbc02123717b2717d9c`.

## Finite next presentation, not yet computed

The regular old four-form source has `P_G=epsilon_p i_p` and `ker P_G=ker i_p` over the polynomial ring. Define `ρ:E→R_rel` by restriction of each of the 310 generators to this regular kernel. Relation-descending maps form `D=ker ρ`. For generic nonnull `p=z`, the kernel is the transverse Spin(10) `Λ⁴(10)` of dimension 210; covariance and polynomial density reduce each generator's relation test to finite exact Clebsch data on that module.

The exact Koszul relation complex now sharpens this description: `ker P_G=im(i_p:Λ⁵V→Λ⁴V)`, so `ρ` is precomposition with `i_p`. The dual complex is exact at the four-form slot, and `D=im(E_3→E_4)` is a free `C[s]` module of rank 154 with primitive momentum degree at most eight. The full proof and graded counts are in `actual-image-curvature-fourform-regular-koszul-presentation-20261031.md` and its exact receipt `actual-image-curvature-fourform-koszul-finite-presentation.json`.

Next form the finite constraint matrix `C=(M_+,M_-,N_old)|_D` using exact source operators, then the image matrix `Fhat|ker C`. The generic-null selector is not just a fixed-point rank: its intrinsic image lattice and radical/right-charge map require a filtered `C[s]` or DVR presentation. Sparse row streaming, exact minors, and Smith or saturated-kernel computation can settle this finite presentation once the generator Clebsch matrices and an integral basis are exported. The prior grade-20 and grade-22 tests cover selected rows of this future matrix, not all 310 generators.

For fixed homogeneous grade `g`, only generators with `n−2m−g` a nonnegative multiple of four can contribute, with coefficient `s^k`, `k=(n−2m−g)/4`. These `s`-multiples may be needed to cancel higher null jets even when they vanish on the special fiber, so a one-grade list of primitive maps is not itself a selector proof. Whether different grades may be summed depends on the permitted engineering-dimension and coefficient category; no mixed-grade no-go follows here.

This bound is specific to the single four-form parent and scalar-superfield target. It says nothing universal about other parents or compensators.
