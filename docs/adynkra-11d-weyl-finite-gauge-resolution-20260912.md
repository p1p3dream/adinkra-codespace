# Explicit finite polynomial-ring resolution of the physical Weyl module

September 12, 2026. Characteristic zero. This resolves the fixed on-shell
module M_W over T=k[p_0,...,p_10]. The module remains annihilated by q=p^2.
No off-shell completion or full supersymmetry resolution is asserted.

## 1. Constant spaces and every higher differential

Use double forms D^(r,s)=Lambda^r V tensor Lambda^s V, with the two exterior
factors commuting. Denote their exterior variables by theta and zeta.
Define the Young transfer operators

```
E=sum_a theta_a wedge i_(zeta,a),
F=sum_a zeta_a wedge i_(theta,a),
E_r=ker(E:D^(r,2)->D^(r+1,1)).
```

For r>=2, the constant projector onto E_r is

```
H_r=I-FE/r+F^2 E^2/[2r(r+1)].
```

Also let G be multiplication by the metric double form of degree (1,1),
and L its trace contraction. The required two trace projectors are

```
Pi_W=I-GL/9+G^2 L^2/180 on E_2,
Q_3=I-G^2 L^2/180 on E_3.
```

Pi_W is the actual Weyl projector. Q_3 removes exactly the metric-square
copy G^2 V in E_3. Put V_0=im Pi_W, V_1=im Q_3, V_i=E_(i+2) for 2<=i<=9.
With delta_x=i_(p sharp) on the first exterior factor, the complete complex is

```
0 -> T(-13) tensor V_9 -> ... -> T(-6) tensor V_2
  -> T(-5) tensor V_1 -> T(-4) tensor V_0 -> M_W -> 0,

d_1=Pi_W H_2 delta_x|V_1,
d_2=Q_3 H_3 delta_x|V_2,
d_i=H_(i+1) delta_x|V_i, 3<=i<=9.
```

The augmentation is the existing physical Weyl section map: double curl
of h_ab=p^c p^d W_ac|bd, reduced modulo q. The free ranks are

```
1144,5434,13068,20328,21780,16335,8470,2904,594,55.
```

These formulas specify all linear higher maps on constant projector images.
No dense minimal-coordinate matrices or q-nullhomotopies are claimed to
have been exported for this sector.

## 2. Young and trace projectors are complete

The transfer operators obey [E,F]=N_theta-N_zeta. On bidegree (r,2),
the three possible sl2 strings have j=0,1,2 steps below a vector killed
by E. On the j-th string, FE has eigenvalue j(r-1+j); F^2 E^2 has
eigenvalue j(j-1)(r-1+j)(r+j). Substituting gives H_r equal to one
on j=0 and zero on the other strings. Hence H_r is a projector with
kernel im F, and

```
E_r = D^(r,2)/F D^(r+1,1),
dim E_r = 55 binomial(11,r)-11 binomial(11,r+1).
```

Here F is injective on D^(r+1,1), since its sl2 weight is positive.
E_r is the irreducible GL(V) module with columns (r,2). Young-symmetry
realizations and traceless orthogonal representations are reviewed in
Bekaert and Boulanger,
[sections 4.2 and 4.3](https://inspirehep.net/files/64d00e635af2c829b70934c000520225).

The metric and trace commute with Young transfer and satisfy
[L,G]=11-N_theta-N_zeta. Iterating this identity gives the metric-trace
decomposition; see also Labbi,
[Corollary 3.6 and section 3.3](https://arxiv.org/pdf/math/0404081).
In the degrees needed at the modified steps, this gives multiplicity-free
orthogonal decompositions

```
E_3 = H_(3,2) + G H_(2,1) + G^2 V,
      dimensions 5005 + 429 + 11,
E_4 = H_(4,2) + G H_(3,1) + G^2 Lambda^2 V,
      dimensions 11583 + 1430 + 55.
```

H_(r,s) here denotes the completely traceless Young space with columns
(r,s), not the projector H_r. These are distinct irreducible SO(11)
modules. Their first two column heights sum to less than eleven, so
no inadmissible or middle-degree splitting case enters. The dimensions
are checked by the exact Weyl formula on the GPU.

On G^2 V, L^2 G^2=180 I; on the other E_3 summands L^2=0. This proves
the Q_3 assertion and its rank 5434. On E_2, the same commutator gives
the stated Weyl projection and rank 1144.

The device independently builds 2160 Pi_W H_2 with double-form operations
and compares every one of its 9,150,625 entries with four times the
previously certified physical P_540. All entries agree. Thus this argument
is joined to the actual physical curvature convention and normalization.

## 3. Global polynomial complex identities

Contraction anticommutes with F, so delta_x maps im F to im F. It therefore
descends to the quotient E_r. The unmodified Young-projected contractions
compose to zero, since delta_x squared is zero and H removes precisely
im F.

Metric transfer preserves the Young spaces. Since delta_x G+G delta_x
is exterior multiplication by p in the second factor, the derivative
of G^2 V is a multiple of G plus another G^2 term. Its Weyl projection
vanishes. Thus d_1 kills G^2 V, and inserting Q_3 in d_1 d_2 does not
change the zero composition. Inserting Q_3 after the next zero composition
also gives zero. This proves d_(i-1)d_i=0 over T at every higher stage.

For the augmentation write delta_y for contraction in the second factor,
epsilon_x,epsilon_y for exterior multiplication by p, and

```
D=delta_x delta_y, Omega=epsilon_x epsilon_y.
```

The physical map is Omega D Pi_W. The operator D commutes with E and F,
so A=H_2 delta_x Z satisfies DA=0. It also commutes with trace L. Direct
exterior algebra gives

```
D G = q-epsilon_x delta_x-epsilon_y delta_y+G D,
Omega D G L A = q Omega L A,
Omega D G^2 L^2 A = 2q Omega G L^2 A.
```

The last equation uses that L^2 A has bidegree (0,0). Therefore

```
Omega D Pi_W A = -(q/9) Omega L A +(q/90) Omega G L^2 A.
```

It is zero modulo q for every polynomial source Z. This proves the
augmentation identity globally, not merely at the witness momenta.

## 4. No constant kernel at the two modified stages

The constant symbol maps are Lorentz-equivariant. Their source summands
in section 2 are pairwise nonisomorphic irreducibles. A nonzero map on
each retained summand is therefore injective on their entire direct sum;
there is no possible cancellation between distinct irreducible images.

The following explicit witnesses establish those nonzero restrictions.
Work over the complexification and choose mutually orthogonal null
vectors u_j=e_(2j-1)+i e_(2j), j=1,...,4. A barred vector below changes
the sign of i; its contraction with u_j is two. Metric multiplication
is denoted G, and tensor factors below are exterior products.

| Map | Source summand | Source before applying the map | Momentum |
| --- | --- | --- | --- |
| d_1 | H_(3,2) | (u1 u2 u3) tensor (u1 u2) | barred u3 |
| d_1 | G H_(2,1) | G[(u1 u2) tensor u1] | u3 |
| d_2 | H_(4,2) | (u1 u2 u3 u4) tensor (u1 u2) | barred u4 |
| d_2 | G H_(3,1) | G[(u1 u2 u3) tensor u1] | u4 |
| d_2 | G^2 Lambda^2 V | G^2[(u1 u2) tensor 1] | u3 |

The tensors before metric multiplication satisfy Young symmetry and have
zero trace. Metric multiplication preserves their Young symmetry and
identifies their indicated irreducible summands. The device verifies
these membership conditions and evaluates the exact Gaussian-integer
output coefficients. The five outputs have respectively 16,32,32,96,192
nonzero double-form coefficients after denominator clearing.

For the first and third rows, contraction removes the last unpaired null
vector and gives a nonzero traceless Young tensor directly. For the second
and fourth rows, delta_x G produces exterior multiplication by the chosen
orthogonal null momentum in the other factor; its Young projection is
nonzero and traceless. For the fifth row, delta_x G^2 gives a nonzero
metric multiple of a traceless (2,1) Young tensor, not the removed G^2 V.
The explicit outputs verify these claims without relying on a presumed
Clebsch coefficient.

Separately, all 121 vector-component/momentum-axis columns of
Pi_W H_2 delta_x G^2 V vanish. The same checks verify Young symmetry,
L^2 G^2=180 on V, and Q_3 G^2 V=0. Thus d_1 has exactly the required
constant kernel before quotienting, and is injective on V_1. All three
E_4 summands survive d_2, so it too has no constant kernel.

## 5. The tail and all-degree exactness

For r>=5, the constant symbol of H_(r-1) delta_x is GL-equivariant after
regarding the raised momentum components as independent dual variables.
Its source E_r is irreducible. The tensor

```
(e_0 wedge ... wedge e_(r-1)) tensor (e_0 wedge e_1)
```

is killed by E. Contracting the first factor along e_(r-1) leaves a
nonzero tensor still killed by E. Hence its projected contraction is
nonzero, proving constant-column independence on all of E_r. The GPU
checks these seven tail witnesses through r=11 as well.

The regularity theorem gives a linear minimal T-resolution of M_W with
the ranks in section 1 and length nine. The augmentation is already
known to be surjective. At each next stage, its kernel is generated in
the next single degree by the corresponding Betti number of generators.
The displayed map has that many independent constant columns in the
kernel, by sections 3 through 5, so those columns generate the entire
kernel. Induction proves exactness in every polynomial degree. The
projective-dimension bound terminates the complex at V_9.

This is the same bounded completeness mechanism as for the fermion
resolution. Character dimensions alone are not being substituted for
map construction or exactness.

## 6. Certificate scope and remaining work

`weyl_biform_operator_library.cuh` supplies the exact factored operators.
The device payload `WEYLRES1` contains the full independently constructed
physical-projector join, dimension data, and the Gaussian-integer witness
buffers. Entries store their double-form basis key and real/imaginary
integer coefficients. The source fixes the basis order and binary layout.

All arithmetic executes on the GPU. The sparse operations enforce their
capacity and coefficient bounds. The largest recorded support is 192
and the largest intermediate coefficient magnitude is 8640. Replacing
the cleared trace coefficient -20 by -19 changes 18,865 coefficients,
providing a wrong-trace-factor control. This mutation does not alter
the operator used for the passing comparisons.

The runner binds the complete incoming 66-suite snapshot, the actual
physical Weyl projector, source dependencies, full memcheck and synccheck,
and identical ordinary report/payload replays. Artifact integrity is not
an independent mathematical review of this proof.

The result supplies all finite T-differentials as explicit projector
compositions. It does not export dense minimal-coordinate matrices,
q-nullhomotopies, the full R-free Weyl resolution, or a compatible full
supersymmetry action on all higher gauge levels. Those are separate
remaining tasks, as is the off-shell auxiliary-completion problem.
