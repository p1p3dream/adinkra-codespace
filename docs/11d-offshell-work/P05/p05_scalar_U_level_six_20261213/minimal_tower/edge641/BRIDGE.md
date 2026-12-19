# Closing 650 and 651 without a generator hypothesis

**Result.** In the [local component problem with the assumptions stated here](PARENT.md),
dim N ≥ 660, hence total generic field rank ≥ **43,253,760**.
This removes the four-parent and stable-head restrictions from the earlier
bound. It does not remove the hypotheses on the positive Tor groups or on
the origin spin character. The argument is necessary only; neither existence
at the bound nor irreducibility is asserted.

## Where the last slot matters

Keep X,Y,L,R and W_h as in [the two-ended calculation](PARENT.md).
The two remaining multiplicities are

    10 tensor (16 + conjugate 16) + 2(45 + 120) + a·1, a=0,1.

At height 11 the top is V=16. At height 10 there is one copy each of
Clifford grades 0,1,3,4 and **three** copies of grade 2. At height 9 there
are five T1=128 and four T2=432. In fact N at heights 3,2,1 gives
V, 2·36, 9 tensor V. The height-9 space is therefore

    (36 + 84) tensor V + V tensor (2·36) + 9 tensor V.

The large-grade test requires grades 2,3 versus 2,4. Each side needs
at least one more grade. Indeed the top identity F(q)X(q)=I sums the
fixed-q Gram operators for the present grades with scalar coefficients,
by multiplicity one. At q=e0 three sample diagonal entries are given by
the [channel table](channels.log); no pair spans (1,1,1).
Thus up to swapping sides the possibilities are 023 / 124 or 123 / 024.

The latter cannot occur. On 024 the two-word image has no V, since the
two missing grades 1,3 impose independent conditions on the two-dimensional
negative swap space for T0. See the [swap matrices](flip.log), or
[direct contraction](crossing.log), determinant 160. Therefore X kills
the entire first singlet, since V times that singlet is V. Exactness would
put this singlet in X(e0)W11. That is impossible: the grade-4 part of
X(e0) is already injective, with positive Gram diagonal 14,8,7 on blocks
of lengths 1,7,8. The matrices are signed permutations so the Gram is
diagonal. The same reasoning applies to Y transposed.

Hence W10 = L + P + R* as a transverse direct sum, with P one spare 36.
Here P lies in the annihilator of R and is complementary to L there;
the complement R* is any equivariant section. On the opposite side P*
is in the annihilator of L. Write L' = L + P, R' = R + P*.

## A first-derivative test on L'

We prove that span X(V)L' contains **at least three copies in total**
among T1 and T2. This holds on the opposite side as well. It is
essential not to assume that the spare 36 transforms separately.

Normalize the first map onto L by

    X(v)z |_J = vᵀ G_J z

for ordered gamma monomials G_J of the allowed grades. This is possible
by multiplicity one and independent choices of coordinates on the image.
For a row I of grade 2, project F(u)X(v) from L to the grade-2 copy in L
or to P. Here X maps W10 to W9 and F returns to W10. The symmetric
part in u,v is fixed by the differentiated square:

    F(q)X(q) = |q|² I - X(q)F(q).

On input J of grade s, the last term into the L row is
h_s qᵀ G_I G_Jᵀ q for some h_s. It is zero into P. The skew part left
undetermined is a scalar for each intersection size t=|I∩J| for which
G_I G_Jᵀ is skew. To see completeness, the odd Clifford-volume
identification gives End(V) as grades 0 through 4. Simultaneous even
axis sign changes distinguish the symmetric-difference mask up to
complement. Thus the bilinear matrix has to be proportional to
G_I G_Jᵀ. Oriented signed permutations relate all pairs with fixed s,t;
the exterior ordering signs are already those of the product.
Consequently the full expression into L is

    δ_IJ uᵀv - h_s uᵀG_I G_Jᵀv + d_(s,t) uᵀG_I G_Jᵀv,

where d is zero for symmetric products. Into P only the d term remains,
with its own coefficients.

Now apply this row to X(v)z from the top. Since X(v)^2=0 the answer is
zero. The h terms sum using F(v)X(v)z=|v|²z at the top. Set w=G_Iᵀv
and M_J=G_JᵀG_I. After removing the outer G_I, the result is

    Σ_J d_(s,t) M_J w wᵀ M_Jᵀ = |w|² I - w wᵀ.

Into P the right side is zero. Orthogonality and signs make transposing
each skew M_J immaterial in this conjugation. Taking I={1,2} suffices
by equivariance. On the 136 symmetric Clifford axes this is a signed
count with right side 15 on the identity and -1 elsewhere.

| L | ordered (s,t) | unique coefficients for output in L |
|---|---|---|
| 023 | (0,0), (2,1), (3,1) | (4,1,1)/4 |
| 124 | (1,0), (2,1), (4,0), (4,2) | (11,6,2,-1)/14 |

For P all coefficients are zero. [Sign count](norm36.log) checks all
136 axes and rejects each one-coordinate mutation. [Independent literal
test](norm_check.log) uses a different Clifford realization and polarizes
the coordinate pairs directly. It checks the proposed rational solutions
over the integers and uniqueness by full-column minors at 32003.

On V tensor the grade-2 input, the operator into V tensor the grade-2
output in L is I - h_2 (G_I G_Jᵀ) + d_(2,1) B, where B includes that
block only for intersection size one. The full product factors through
V and vanishes on T1 and T2. B has eigenvalues 14,5,-2 on T0,T1,T2
respectively: [literal check](norm_check.log) tests its annihilating
polynomial on all 576 columns and traces of powers 0,1,2 are 576,0,8064.
The multiplicities fix the assignment. Thus on T1,T2 the composite
has eigenvalues (9/4,1/2) or (22/7,1/7), all nonzero. The corresponding
output into P is zero.

This forces one T1 and one T2 in X(V)L. Moreover, the map from W9
sending z to the function u ↦ projection of F(u)z onto P vanishes on
those copies. But on P itself the projected F(q)X(q) is |q|² times
identity, since X(q)F(q) lands in L. It cannot factor just through
T0, dimension 16 < 36. Only T0,T1,T2 occur in V tensor P. Hence at
least one **additional** copy of T1 or T2 is necessary in X(V)L'.

## The contradiction

The two enlarged images X(V)L' and Y(V)ᵀR' annihilate each other:
Y kills L', so YX kills it too. The latter transposed image annihilates
all X(V)W10 because YX lands in L, killed by R'. Thus the mixed-map
rank still adds to both multiplicities by the same filtration as before.
Its T1 and T2 ranks are at least two each, by the swap minors on grades
2,3 by 1,2 and 2,3 by 2,4 respectively. [Both frames](close.log)
give nonzero integers.

    copies required across T1,T2 ≥ 3 + 3 + 2 + 2 = 10
    copies available             = 5 + 4         =  9.

This excludes both inventories. It is an obstruction to strict brackets
on this quotient with these local data. It says nothing about a theory
closing only by the equations or changing the vertex gauge data. The
ordinary origin comparison 583, nonzero-null 256 and matched-image
defect 329273 remain separate.
