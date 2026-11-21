# Grade-14 vector parent retains the incoming odd-16 obstruction

Date: 2026-10-31. Scope: the split characteristic-zero generic-null DVR of the specified polynomial grade-14 vector-parent construction. This is not a universal irreducibility theorem.

## Construction and claim

Use the normalized 935 intertwiner to define

```
L(v,p)=Weyl(iota_935(STF(v p^3))) : V tensor U -> U,
C'_L=L^-1(C_sigma),
I'_L=Fhat L(C'_L)=Fhat(C_sigma intersect im L),
```

where `C_sigma=ker M_sigma intersect ker N_old`, with either saved sign branch. The scalar-retention calculation already proves that the complete reduced scalar image lattice of `I'_L` equals that of `I_sigma=Fhat(C_sigma)`: both are `O m(s)`, and the explicit vector-parent scalar has coefficient `99/8+O(s)` on `m(s)`. The old scalar generator has ambient valuation three, but is primitive in its **intrinsic** image lattice.

This note proves the additional equality of the **even radical-degree odd-16 isotypic image lattices**. The previously proved nonzero incoming radical action into the old scalar line therefore persists in the new intrinsic fiber. Consequently this grade-14 vector-parent carrier has no physical `44+84|128` **quotient** over this DVR. It may still contain the embedded physical socle; the result does not establish or exclude a global splitting in another carrier.

## Exact finite high-envelope gate

Work in the fixed active-`Q` Morita multiplicity `K=S_D tensor End(S_rad)`, with radical PBW degree `N`. The saved auxiliary `sl2` analysis shows that the target Spin(9) type `16` has one spin-7 and one spin-6 high envelope. Let `P` project onto `q^2=36` and even `N`. The `N=2` projection onto that envelope is an isomorphism: its exact overlap scalars are `9/512` and `1/2048`. The statement is **not** that the entire, much larger `K_{16,N2}` has multiplicity two. Correction: `K_{16,N0}=0`. Degree zero on `End(S_rad)` is the identity line, so `K_N0=S_D tensor 1=44+84|128` and contains no `16`. The earlier nonzero assertion confused one radical Fock factor with the diagonal operator factor. The weaker fact `P K_{16,N0}=0` used by this proof remains true; see the [exact N0 contraction receipt](../results/direct_splitting_grade14_radical_n0_20261031/receipt.json).

Two explicit transverse source maps `16 -> V9 tensor K_{N1}` use the physical `84` and the radical Clifford-operator `Lambda^1(16) subset End(S_rad)`:

```
X4[l,ijk,a;alpha] = (Hrad Gamma_[lijk])[a,alpha],
X2[l,ijk,a;alpha] = delta_li(Hrad Gamma_jk)[a,alpha]
                    -delta_lj(Hrad Gamma_ik)[a,alpha]
                    +delta_lk(Hrad Gamma_ij)[a,alpha].
```

The radical label is the **full endomorphism operator** index, not a freely chosen second spinor without its dual. The [raw probe receipt](../results/direct_splitting_grade14_odd16_n2_probe_20261031/receipt.json) checks all 36 transverse Lie generators, all 16 source spinors, and both maps, with 435,456 exact coordinate comparisons. The corrected charge-dual join `T=C(Gamma_v1+Gamma_w1)` intertwines the derivative-label `-Sigma^T` with the Fock action and preserves both null Clifford pairings. The global polynomial `L` and `q` are Spin(9)-equivariant, so the two outputs after `P` are intertwiners `16 -> P K_{16,N2}`.

At `s=0`, each transverse `L_i` has one radical generator, so `L(0)X4` and `L(0)X2` have `N=2`. The earlier **raw** 2-by-2 minor in `K_{16,N2}` was insufficient, since lower auxiliary spins can be killed by `P`. The corrected [high-projection receipt](../results/direct_splitting_grade14_odd16_high_projection_20261031/receipt.json) applies the unnormalized exact polynomial

```
P_num = product_(m=0..8, m!=6) (q^2-m^2)
```

to the complete first-two-Fock-factor outputs. It uses the pinned `q=-(1/2) sum_a c_a (Pi g_(15-a)) tensor (Pi g_a)` action and verifies `(q^2-36)P_num y=0`. In third-factor Fock column 7, source spinor `alpha=0`, first-two-factor coordinates `(1,110)` and `(1,158)` give a nonzero determinant: `480 mod 65521` and `61467 mod 65537`. The modular denominators `130`, `192`, `2`, and the projector normalization are units at both primes. A nonzero modular minor proves nonzero characteristic-zero determinant. Column 0 projects to zero and is retained as a negative coordinate control, not mistaken for a zero map.

The fixed-column extraction is valid here because each full source-output map is equivariant. If both maps landed in one target `16` copy, Schur's lemma would make their images of the same `alpha=0` proportional in the **whole** tensor, hence in every Fock column. This nonzero minor rules that out. Since the `P K_{16,N2}` multiplicity is exactly two, the two projected maps form a basis of it. The finite-field calculation is a rank witness, not an assumed exact value for the two incoming radical coefficients.

## Integral lattice generation

Let `O` be the fixed-frame split DVR with uniformizer `s=p^2`, and write `F=Fhat/115075344384000`. This scalar unit does not change an image lattice. The saved operator identity is

```
F(s)_(l,k) = s^(8+(k-l)/2) F(1)_(l,k)
```

between radical PBW degrees `k,l`. The exponents in actual nonzero blocks are nonnegative integers. `F(1)=F(1)P` on the even target-16 sector, and the preceding N2 overlap makes `P:K_{16,N2}^{high} -> P K_{16}^{even}` onto. Thus, for every homogeneous even-degree source `e_k`, choose a constant `e_2 in K_{16,N2}` with `F(1)e_k=F(1)e_2`. The scaling identity gives the exact integral identity

```
F(s)e_k = s^((k-2)/2) F(s)e_2,       k=2,4,...,16.
```

For `k=0`, `P e_0=0`, so `F(s)e_0=0`. Hence the entire old even-`N`, type-`16` image lattice is generated over `O` by `F(s)K_{16,N2}`. No odd-16 Smith invariant is assumed.

Let `y_j(s)=L(s)X_j` for `j=4,2`. Both are `O`-integral Spin(9) type `16` source vectors. The two old source constraints vanish identically over `O` on the **complete** Morita type `16`, so `y_j(s) in C_sigma` for either branch. The [high-projection receipt](../results/direct_splitting_grade14_odd16_high_projection_20261031/receipt.json) also scans all 366,112 saved records in the nine transverse Weyl-series columns: every term has odd radical PBW degree. The charge-dual `T` preserves the radical/active split, so this holds in the joined frame. Applied to `N=1` inputs, the full series `y_j(s)` has even `N` at every order, and `y_j(0)` has pure `N=2`.

The two `P y_j(0)` form a basis of the two-dimensional high slice. Therefore `F(s)y_j(0)` generate `F(s)K_{16,N2}` over `O`, since all these inputs have the same `N=2` scaling. Moreover `y_j(s)-y_j(0)` lies in `s K_{16}^{even}`, so

```
F(s)y_j(s) = F(s)y_j(0) mod s I_{sigma,16}^{even}.
```

The left side belongs to `I'_{L,16}^{even}`. Thus `I_{sigma,16}^{even}=I'_{L,16}^{even}+sI_{sigma,16}^{even}`. The quotient is finite over the local ring `O`; Nakayama's lemma gives

```
I'_{L,16}^{even} = I_{sigma,16}^{even}.
```

This is equality of image **lattices**, not equality of pointwise null images or of all source spaces.

## Incoming map and boundary

The saved two-constraint nonsplitting theorem proves that at least one incoming radical-charge coefficient from the old odd `16` is nonzero on its unique scalar intrinsic-fiber line. The scalar image lattice is unchanged here, and its generator has odd radical `N` only. A radical charge reverses `N` parity; therefore any contribution to that scalar line comes from the even-`N` odd-`16` lattice just proved equal. The charge acts by the same ambient operator on the equal sublattices. Its intrinsic map into the scalar line is therefore unchanged and nonzero. A physical quotient would have to kill every such incoming image, so none exists for this specified `I'_L/sI'_L` carrier.

The conclusion is local at the split generic-null divisor. It does not exclude other vector-parent constraints, derivative-mixing/gauge quotients, compensators, nonlocal projectors, or a different prepotential. It does not prove off-shell eleven-dimensional supergravity irreducibility, an Einstein-equation extension, global polynomial descent through the origin, or nonlinear closure.
