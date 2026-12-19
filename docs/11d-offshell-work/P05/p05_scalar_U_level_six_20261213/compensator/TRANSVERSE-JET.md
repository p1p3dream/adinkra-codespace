# A mixed-bracket test removes the entire 1728 branch

In the [component setup](../minimal_tower/edge641/PARENT.md), let T be
the nonzero top doubled-height subspace of the vertex fibre at height
m>4, and U the next subspace. These letters in this note denote finite
vector spaces, not the momentum ring or an unconstrained superfield.
Then

    dim U > 16 dim T.

No choice of multiplicity lines, outgoing operator, invariant pairing,
or free superfield resolution is assumed. In particular this eliminates
line 4 in [the three-type list](THREE-ORBIT.md) for **all** multiplicities,
not just 1728. The argument supersedes single-mask and shared-line
screens for this branch.

## The transverse derivative

The lowering and raising half labels are both the 16 of Spin(9), denoted
S. Assemble the vertex actions as

    X : S ⊗ T -> U,             Y : U -> S* ⊗ T,

so Y has every raising label as an output index. At zero momentum
Y X=0, since the charges anticommute and every raising label kills
the top. At each of the nine transverse momentum derivatives i, with
the mixed bilinear normalized by a common nonzero scalar, we have

    Y'_i X + Y X'_i = gamma_i ⊗ 1_T.                         (1)

Indeed lift the charges equivariantly to the minimal component cover.
The bracket error factors through the first relation matrix, with
zero constant and linear output of absolute height at most four by
ordinary Tor₁ and the vector momentum. Thus the error drops out on
projection to T. Transverse differentiation has height zero, so the
other ordering, with the raising operator acting first on T, vanishes
also to first order. The prime on X or Y is the corresponding block of
the derivative. This argument does not assert a strict bracket on the
whole cover. The mixed bracket is the Spin(9) vector in S tensor S:
both equal-height products have weights ±2 and the translation bracket
is onto. Multiplicity one identifies the transverse components with
the nine gamma matrices after identifying the two spinors by the
invariant form. An overall sign or common factor is immaterial.

At an anisotropic label q the single-sign normal derivatives on the
top give X(q) injective and Y(q) onto by the same bracket argument:
the returning block composed with X(q), respectively Y(q) composed
with its entering block, is a nonzero scalar identity. Here the
derivative has opposite height to the vertex half operator. Equivalently
use the transposed single-sign identity for the second assertion.

## Equality is impossible

Set A=ker X and B=im Y. From (1), (gamma_i ⊗ 1)A lies in B for
every i. Each gamma_i is invertible. Thus

    dim U ≥ rank X + rank Y = 16 dim T + dim B - dim A ≥ 16 dim T.

If equality holds, all nine translates of A equal B. Hence A is
invariant under all gamma_j^{-1} gamma_i acting only on S. Their algebra
is End(S): the 256 even Clifford blades form a basis. Therefore
A=S ⊗ T' for a subspace T' of T (apply the matrix units). Injectivity
of X(q) forces T'=0. Now B=0, contradicting surjectivity of Y(q).
This uses the **same** A and B for all nine transverse directions.
A single invertible mixed bracket would not suffice.

## Character consequence

The first two height layers of the massive simple have dimensions
1,16 at heights 8,7. If n is the highest doubled first coordinate of
the massive multiplicity N, the leading layers of the component fibre
therefore have dimensions

    dim T = dim N_n,       dim U = 16 dim N_n + dim N_(n-1).

The ordinary Tor correction has height at most two and cannot change
these numbers. Thus **the next height must be present** in N. The
weights within one D5 irrep have constant first-coordinate parity.
For line 4 all three labels have odd first coordinates, so N₂ is
absent. In particular 2304 = 16·144 at 1728 is forbidden, even if the
two tops share channels.

The same test leaves only lines 3, 7 and 11 among the 14 supports:
it requires a highest first coordinate n-1 among the other orbits.
Lines 3 and 7 were removed in THREE-ORBIT. On line 11 let a,b,c be
the multiplicities in the saved order. The 65 requires c ≥ a+1,
and the cone rays require b ≥ c. Hence already

    770a + 1440b + 7392c ≥ 18434.

This is a necessary lower bound for **exactly three outer orbits**,
not a bound for arbitrary support or a decision about physical equations.

## Checks and continuation

[Direct native check](mixed_native.rs) splits the archived 32-spinor
translation forms at the first mode, without identifying a positive
bilinear form in split coordinates. There are two invertible single-half
blocks and nine purely mixed forms. After normalization by the last
mixed matrix, the eight independent ratios generate 256 orthogonal
products with Gram 16 I [over integers](mixed_native.log). The span
argument is dimension-sensitive: the even algebra on just two transverse
axes in 4D has dimension two, not End of a two-component half. One
must not carry this step over to old minimal; [the actual control](../comparison_tower/OLD-MINIMAL.md)
also has a different gauge resolution.

[Adjacent transfers](ADJACENT.md) settle the last line. The [narrower
sharing analysis](SHARING.md) is not required for either exclusion.
