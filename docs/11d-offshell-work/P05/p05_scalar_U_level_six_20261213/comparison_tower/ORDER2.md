# What survives a second spinor derivative?

Use the same completed, complexified linear problem as [FIRST-ORDER](FIRST-ORDER.md).
Here weight two means homogeneous with c of weight one and momentum
of weight two. The maps are strict on the ordinary incoming quotient,
into sums of unconstrained theta modules. The tests below concern
freeness of their **images**, not invertibility of a kinetic form.

## Complete homogeneous symbol inventory

Every such map on the cubic cover killing D_2 has the form

    P (sum_i e_i tensor c_i) D_3,

where P acts on spinor tensor Gamma_4. Indeed its two-letter coefficient,
viewed as a map on Gamma_3 tensor exterior^2 spinor, kills im d_2 in
that strand by the three-letter equation. At theta degree two the
ghost-three Koszul homology is zero [resolution](CROSS-CUT.md), so
the coefficient factors through d_3. Take the same P on the true
operators (normalize the two-letter coefficient by evaluation on theta
degree two at momentum zero). The difference is a pure momentum
matrix killing D_2, hence zero by generation. Equivariant choices use
complete reducibility. The word convention is left contraction twice;
a common exterior sign is absorbed in P.

The coefficient space before choosing output rows is

    ker(spinor tensor Gamma_4 -> Gamma_5).

Indeed ghost-four homology vanishes at theta degree one. Equivalently
the ambiguity on rows is the transpose of multiplication onto Gamma_5.
The quintic splits into the three highest products x b², x³ b and x⁵
of [PLANE](PLANE.md); these are nonzero in the domain and the dimensions
sum to 313248 from the graded resolution. The minuscule tensor rule
adds each spin weight giving a dominant sum once. [Exact table](order2.log),
[code](order2.rs): 1178528 symbol coordinates, ten single types and
four double types. In the table the low-to-high input bits are 1144,
17160, 28314. The quotient removes one copy at each quintic weight.
For example the 24960 row may be represented through 1144 or 17160:
the relation between these two descriptions is proved below from D_4 D_3.

## All outputs taken through the 1144

Assume the operator factors through the projected F of [LAST1144](LAST1144.md),
followed by one nonzero covariant contraction P c. The exact ray solution
k there still lifts if this new image is free. Differentiating along v
and using F(0) k=0 forces

    P contraction ( F(0) u + F_v k ) = 0.

Write Z for the expression in parentheses. Take theta degree 19,
and its component in coefficient grade 8 times H and three pair letters.
To see this component must vanish, fix any one omitted core letter s
of doubled grade g=1,3 or 5. Read the output with precisely the other
15 core letters and the three given pairs, in coefficient grade 8+g.
Only contraction of s can contribute: all possible replacements beyond
the displayed letters other than s have negative grade, and the input
coefficient cannot exceed 8. Thus each such coefficient z of Z
must satisfy P(s tensor z)=0 for all core letters.

The possible output types from this input are 1408, 10240 and 24960,
of maximum grades 9,11,13. In each case the test on the grade-8 input
is injective **jointly** over s. The kernel is Levi stable on the
irreducible grade-8 component. It is proper: project a highest vector
of the output embedded in 1144 tensor spinor to the highest 1144
coefficient. This is nonzero by the maximal occupied weight argument
of SLOTS4; the remaining spinor has grade 1,3 or 5. Pass to the
projection by compact adjunction. This contradicts the jet read 2.
Thus no nonempty collection through this input alone gives free image.

This proof also works for a pure r-letter symbol after F, provided
the symbol is nonzero on the grade-8 component tensored with exterior
r of the core letters. Use H with r letters omitted instead. Any other
choice of contracted letters loses grade, and joint injectivity is
again by the irreducible input. At zero the operator must be purely
of this contraction order, and the whole map must factor through F
so that the ray solution survives. This is a sufficient test, not a
claim that every higher symbol has that restriction.

## Outputs taken through 17160: a high-weight test

Assume only this intermediate is used, optionally with other outputs
through 1144 that vanish identically on the grade-18 slice. On the
two rays of [TOP17160](TOP17160.md) we still have precisely the binary
input Sym³ W and the 12 free zero-grade theta letters below the filled
positive factor. The intermediate of grade 6 is U tensor Sym² W with

    A_(i,j) = a_i f_j + b_i f_(j+1),     j=0,1,2.

Here U is the orthogonal six, W the binary spinor, and a,b denote
the two zero-grade contraction-minus-wedge labels. A chosen output
whose maximum first-four grade exceeds 6 detects A injectively on
this slice: read the theta coefficient with one particular positive
letter missing and the zero-grade letters fixed. Only contraction
of the missing letter contributes, since the intermediate has all
positive letters filled and no negative ones. The highest-vector
argument above applies to the irreducible intermediate top, with
positive letter grade 1 or 2. The types from this route with that
property are 45056, 36960, 91520, 160160 and 137280. Thus for any
one of these the original two-ray contradiction holds.

## Outputs with maximum first-four grade exactly 6

Read the output top with the positive theta factor intact. Only
zero-grade letters enter. From the doubled weights in the table,
subtract successive first-four coordinates and divide by two for
the SL(4) labels, and use the fifth coordinate for SL(2). The list is

| dimension | doubled weight | Levi top |
|---|---|---|
| 28512 | 53311 | exterior² U times W |
| 4224 | 33333 | scalar times Sym³ W |
| 5280 | 33331 | scalar times W |
| 24960 | 55111 | symmetric traceless U-pair times W |

The traceless case **does** occur; for an isolated row it is covered
via 1144 above. Indeed D_4 on 1144 only takes values in the 24960
by the quintic list. It is nonzero by multiplication by x. D_4 D_3=0,
and the 28314 cannot feed the 24960. Thus the nonzero composite via
1144 equals the negative composite via 17160, after aligning the
two coefficients by multiplication. Nonvanishing of the first
composite follows also from its detected jet above, without assuming
a trace convention. This proves the equivalence used in the inventory.
The other three tops are each multiplicity one in
(U tensor W) times (U tensor Sym² W); the highest-vector argument
shows the displayed projection is nonzero there.

Use a null basis for the two labels of a nondegenerate binary form,
so a_i²=b_i²=0 and {a_i,b_j}=h delta_ij with h a nonzero multiple of
the ray parameter t. Distinct sites anticommute. Work first over
k((t)); identify a with annihilators, b/h with creators on a simple
six-mode Fock space, with arbitrary multiplicity. Let n count
occupied sites. In particular sum b_i a_i = h n, sum a_i b_i=h(6-n).

* For the exterior pair, binary contraction gives a_i A_(j,l) +
  b_i A_(j,l+1) alternated in i,j, for l=0,1. For i different from j
  this is twice the sum of aa on f_l, (ab+ba) on f_(l+1) and bb on
  f_(l+2), with site order i,j in every term. The three outputs have
  respectively zero, one and two occupations on those sites. They
  vanish separately. The mixed operator exchanges the two single
  occupations invertibly. For all site pairs, f_1 thus has only n=0
  (mixed and aa vanish), f_2 only n=6 (mixed and bb vanish).
* For the trace with Sym³ W, the alternating identification sends the
  new spinor label to (b,-a) up to common sign. Symmetrizing into
  three tensor slots with j second indices gives, up to the common
  third, sum_i ((3-j)b_i A_(i,j) - j a_i A_(i,j-1)), omitting terms
  with zero prefactor. Squares drop out, leaving
  h ((3-j)n - j(6-n)) = h(3n-6j) on f_j. Thus f_1 has n=2.
* For the trace with W use sum_i (a_i A_(i,l)+b_i A_(i,l+1)).
  This is 6 h f_(l+1), l=0,1. Hence f_1=f_2=0.

In all three cases a_1 a_2 a_3 f_1=0 in label notation numbering
sites 1 to 6. This **polynomial operator identity on a solution**
holds integrally: it holds on the generic fibre, its entries contain
no inverse t, and the original exterior space is t-torsion-free.
No specialization of the Fock splitting or its number operator
has been made.

On the first ray use f_0=product_i theta_(i,1), all other entries zero.
Every A vanishes identically. On the second ray the null labels are
e'_0=e_0+e_1 and e'_1=e_0-e_1. The original pure cube of e_0 becomes
the cube of (e'_0+e'_1)/2, so f'_1 at reduction would be one eighth
the same exterior product in the unscaled theta frame. Here labels
are dual to the multiplying polynomial spinor, as in TOP17160:
contraction on a tensor with entries f_j evaluates c on each vector
slot. Thus a'_i at zero is the sum of the two original derivatives.
Three successive such derivatives give a nonzero multiple of the
last three second letters. Contradiction. All arguments on this
slice use grade-preserving ray operators, so other input grades cannot
cancel it. [Independent occupation controls](order2_top.rs) with
[output](order2_top.log) use the 64 basis states.

The listed exclusions do not cover arbitrary linear combinations
through different intermediates. In particular the four double
types have genuine multiplicity choices, and conditions established
for distinct images cannot simply be intersected.
