# Exact regular four-form relation complex and finite source presentation

Let `R=Q[p_0,...,p_10]`, `V` be the 11-dimensional vector representation, `S` the spinor, `s=p²`, and `P_G=epsilon_p i_p` on `R⊗Λ⁴V`. Here `i_p` contracts with the momentum covector and `epsilon_p` wedges with it.

## Complete regular relations

The contraction maps form the Koszul chain complex

`... → R⊗Λ⁶V --i_p→ R⊗Λ⁵V --i_p→ R⊗Λ⁴V --i_p→ R⊗Λ³V → ...`.

It has `i_p²=0`. The eleven momentum coordinates are a regular sequence in `R`, so this complex is exact at every positive exterior degree. In particular,

`ker(i_p:Λ⁴→Λ³) = im(i_p:Λ⁵→Λ⁴)`

as polynomial modules. Also `i_p epsilon_p + epsilon_p i_p=s`. If `P_G A=0`, applying `i_p` gives `s i_p A=0`; since `s` is not a zero divisor, `i_p A=0`. Thus the **complete regular old curvature relation module** is

`ker P_G = ker i_p = im(i_p: R⊗Λ⁵V → R⊗Λ⁴V)`.

This is not the larger pointwise kernel that appears after setting `s=0`. The distinction is exactly why earlier pointwise-null relation exclusions were rejected.

## Dual cochain and factorization

Put `Y=R⊗Λ* S` and `E_k=Hom_R^Spin(11)(R⊗Λ^kV,Y)`. Precomposition defines

`E_3 --δ_3→ E_4 --δ_4→ E_5`, `δ_k(T)=T∘i_p`.

The composition `δ_4δ_3=0` follows from `i_p²=0`. Because `Y` is free over `R`, the dual Koszul cochain computes `Ext_R^k(R/(p),Y)`, which vanishes for `k<11`. Taking Spin(11) invariants preserves exactness degree by degree in characteristic zero. Consequently

`ker δ_4 = im δ_3`, and `ker δ_3 = im δ_2`.

Therefore every **polynomial equivariant** four-form source map that annihilates all regular old curvature relations is `T=U∘i_p` for some polynomial equivariant three-form source map `U`. The lift `U` is not unique, with ambiguity `im δ_2`. This is source-level factorization only. `U` need not satisfy `C_σ`, and a map might descend only after applying `Fhat` even if its source map fails this strict relation condition.

The differential `δ_k` raises momentum degree by one at fixed theta level. Thus it lowers source grade `g=n−2q` by two. This grading is retained in all finite matrices.

## Exact finite ranks

Fischer decomposition over `Q[s]` gives finite free modules `E_k`. Exact B5 character inventories yield their free ranks:

| k | 0 | 1 | 2 | 3 | 4 | 5 |
|---:|---:|---:|---:|---:|---:|---:|
| rank over Q[s] | 35 | 61 | 103 | 231 | 310 | 296 |

The relation-descending module `D_4=ker δ_4=im δ_3` is free over the PID `Q[s]`. Its rank is `231−103+61−35=154`. Its primitive momentum-degree counts are:

| q | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| generators | 0 | 18 | 21 | 24 | 40 | 29 | 13 | 6 | 3 |

The graded Hilbert numerator is `t E_3 − t² E_2 + t³ E_1 − t⁴ E_0`. Its 154 positive coefficients give the displayed free basis degrees. Exact grade controls reproduce the independently enumerated families: grade 20 has `13` Hom and `6` regular descendants; grade 22 has `9/4`; grade 24 has `6/3`; grade 26 has `4/2`.

The producer receipt is `actual-image-curvature-fourform-koszul-finite-presentation.json`, SHA `5376d2ee2153f6700e3eca83b10caef9da1c1949aedd336482189d62a4204da8`. Its independent graded audit is `actual-image-curvature-fourform-regular-koszul-rank-independent-audit.json`, SHA `a52d0f1f7c1667b4e8d44748ada06fa37acc9e6908d1b565fd86e0a9209ab5b7`. The 310-generator ambient source-Hom receipt and independent character audit are `actual-image-curvature-fourform-source-hom-exact-inventory.json`, SHA `1494cbc7b040a010103c2f2cb78d2599948c3cecf5de6dad32fa620d3d1893bb`, and `...source-hom-exact-independent-audit.json`, SHA `1d7f5b6790b1da22e281041307ebfff8b5bbbd73abb9a282aae24ad0438bf096`.

## Remaining finite matrix problem

The strict source problem is to impose `M_σ T=N_old T=0` on `D_4`, separately for `σ=+,-`. Then form the `Fhat` image and test the **intrinsic** null-specialized image lattice under graded right supercharge and null rotations. The source factorization and free rank 154 make this a finite `Q[s]` matrix problem, but the exact Clebsch columns and integral image-lattice saturation have not all been exported. No universal no-go or off-shell formulation follows from this source-level theorem.

The weaker image-only descent condition is `Fhat∘T∘i_p=0` on the ambient rank-310 module. It may admit maps outside `D_4` and must be analyzed separately before any broad curvature-parent exclusion.
