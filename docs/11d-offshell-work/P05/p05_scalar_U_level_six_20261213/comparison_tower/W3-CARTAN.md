# Two weight-three tests on the Cartan differential

Under [the ordinary comparison and free-image assumptions](WEIGHT-TWO.md)
and the [Cartan section assumptions](PENCIL.md), consider any nonempty
selection of the two output types of doubled highest weights 66644
and 66642, **with no other outputs**. The image is not free at the
momentum origin. Both tests need characteristic zero. This is not a
claim about arbitrary weight-three mixtures.

## Identifying the maps

Write w(x)=(Gf)(x), a Cartan quartic with c(x)w(x)=0. Here x is a
spinor point; differentiation in x never differentiates momentum.
Use [the hole frame](TWO-FLIPS.md) at a highest point x. Set
x_i=X_i x, x_ij=X_i X_j x for distinct short lowerings, with c_i
and c_ij denoting the corresponding opposite derivatives. Put
w_i=dw[x_i]. With i=5,j=4 the two highest coordinates are

    A = c_i c_j w,
    B = 3 c_i c_ij w - c_i c_j w_i.

In fact A is highest and if T=c_i c_ij w then B=4T-X_i A,
where X acts on the point, letters and polar arguments, not f.
The short raise E_i sends T to A: the term c(x)c_ij w vanishes
by the cycle equation and the zero vector bracket by weight.
E_i X_i A=4A. The adjacent replacements towards the last holes
kill T by repetition and X_i commutes with the simple long raises.
For A the short raise gives c(x)c_j w=0. These are identities of
operators. At zero momentum A has exterior part x_i,x_j,x on
the cubic x^3. For B the x^3 term with exterior x_i,x_ij,x
is independent of the term with x^2 x_i. The derivative on c(x)
itself contributes a repeated exterior letter there. Thus both are
nonzero. By the [inventory](weight3.log) each occurs just once,
with no momentum ambiguity. Hence the Cartan realizations are the
actual rows up to invertible constants, on the surjective cubic cover.

The joint equations are A=T=0 in all frames, since annihilating
the A module includes its descendant. For A alone all pairs of
one-flips suffice. For the joint test add all repeated-index T
equations and their polarizations in i. Indeed the Levi changes the
five holes linearly. The unipotent point stabilizer lowers the
number of holes in each argument, contributing only A or terms
containing x, which vanish by the cycle and the same bracket test.
Thus these equations at a point do not depend on the chosen frame.
The one-flip kernel of [PENCIL](PENCIL.md) is included in the joint
one: c_i anticommutes with c_ij, by weight.

## Generic kernel on im G per Clifford simple

Use the five lowest vectors, signed coefficients v_h, nilpotent
strings, oscillator signs and density proof of PENCIL. For
x(t)=empty - t {5} take the entire frame transported by 1-t X_5,
now X_i = exterior creation times parity. One-flips are {5} and
{i}-t{i,5}. In the code two(i,j) is **minus** the ordered x_ij:
for i<j it is {i,j}-t{i,j,5} with repeated modes omitted. For B
alone we need only necessary equations in this frame, polarized
in i. The stored derivative dots_i is **minus t times** w_i:

* For i=5 it is t times the pencil derivative.
* For i<5 let R_i replace 5 by i and P_i create i,5 in that
  order. Then (R_i+t² P_i)x(t)=-t x_i(t). Both are positive D5
  operators. As the tensor is highest, differentiation in that
  direction is exactly the action on the output F.

Thus tB reads -3t c_i c(two(i,j))w + c_i c_j dots_i. These are
polynomial identities; no condition at an isolated sampled point
is being lifted. [Sign controls](w3_sign.rs) check the exterior
highest coefficient, the transported frame and Clifford form,
rejecting both a sign change and the coefficient 4 [log](w3_sign.log).

The [joint and A reader](w3_cartan.rs) and [B reader](w3_short.rs)
each cover 382 possible highest weights and 31,699 variables. Modular
ranks at 65521 give **upper** bounds on rational nullities. For
A the [reverse integral solve](w3_high.rs) supplies independent
vectors by free coordinates and checks every equation. The unused
cost field is not a character coefficient. For the pair, the
68804 of PENCIL suffices except at 22200 and 3111±1, each needing
one additional copy. [Exact substitutions](w3_exact.log) give
nullities 3,2,2 there (ranks 25,24,24). The density argument applies
to A and the joint equations as they are frame independent. For B,
joint inclusion attains the entire upper bound weight by weight:

    output      dimension of X     exterior-power multiplicities of F(X+2)
    A                 769020        99 269 581 942 1125 580
    B or A+B           69212        38  50 122 215  225 106

See [upper A and joint](w3_cartan.log), [upper B](w3_short.log),
[lower A](w3_high.log), [join](w3_join.log) and the independent
[alternating fold](w3_scalar.log). Equal generic kernels for B and
A+B imply equal kernels over the momentum ring, by torsion-free
targets. This is **not** a claim that their specialized kernels agree.

## Vertex obstruction

Let L be the kernel on the Cartan cubic cover; a free image makes
it a summand. In each row of the table the alternating sum through
one middle half is 14. By [SCALAR-JET §1](SCALAR-JET.md), transporting
the character of L to zero and subtracting even the full kernel
of d_3 gives

    dim (d_3 L0)^Spin(11) >= 14 + 1 - 0 + 0 - 2 = 13.

For the reverse bound evaluate at the empty point. The invariant
quartic is determined there, has weight (-4,-4,-4,-4,-4), is Levi
invariant for SL(5), and is killed by the fifth power of the last
short raise E. By the cycle and A, no full mask and at most one
four-bit letter can occur. In the joint case, if that letter is
missing i, no triple complementary to {i,j} is allowed: contract
with c_i c_ij at zero. These coordinate deletions cannot cancel,
since contraction on monomials containing the required letters
is injective.

The [joint](w3_symbol.rs) and [A](w3_high_symbol.rs) integer bounds
split into no high letter, and one high letter missing 5 up to
permutation. Enumerate all remaining masks by two halves, impose
signed permutation orbits and adjacent raises, then E^5 with
both sets of columns together at each degree. Each adjacent
exchange includes the determinant sign (-1)^(d/2-2), the internal
shuffle on each spinor mask and the theta exterior shuffle.
The [joint bound](w3_symbol.log) is 12: the high part adds nothing,
even allowing cancellation. This excludes B and the pair.
The [A bound](w3_high_symbol.log) is 13, tight only if **both**
degree-14 slots lift.

### The missing degree-14 lift for A

Lift equivariantly through the first momentum jet. The only
correction to degree 14 needed here is linear in momentum at
degree 16. Work over the first jet ring. For a empty or a singleton,
write iota_a for contraction paired to theta_(31-a) by sigma(a)
as in SCALAR-JET. Set

    O = sum_a sigma(a) theta_(31-a) wedge gamma(p)a,
    c_p(a) = (1+O) iota_a (1-O).

Indeed each gamma(p)a uses only low letters, so contraction of O
is gamma(p)a; quadratic momentum terms vanish. Thus the necessary
and sufficient point equations (cycle and A) have the form
w=(1+O)(v+u), with v constant and u linear, each using no full
mask and at most one four-bit letter. The sum defining O is a
Levi contraction, so these separate low-coordinate variables
satisfy the Levi conditions. Impose E^5 on the **completed** value
using the contragredient momentum action, not just its theta part.

[First reader](w3_first.rs) gives 88,539 monomials, 849 signed
orbits, 59 Levi columns and joint nullity at most **two** over Q
by reduction at 32003 [log](w3_first.log). The count of basis
vectors with nonzero leading part is not their projected rank.
Nor is the sign variant's nullity a sign test. The
[horizontal certificate](w3_horizontal.rs) reconstructs a nonzero
solution with v=0 and checks its weight, support, signed permutations,
adjacent raise and E^5 over the integers. Its 5292 coefficients have
absolute value at most four. A dual sign change and deletion of an
entry both fail [log](w3_horizontal.log). Therefore the projected
dimension is at most 2-1=1. [Reverse control](w3_jet_control.rs)
at 65521 applies the original ordered operators directly on all
59 completed columns, detects wrong signs and omitted high terms,
and finds projected dimension one [log](w3_jet_control.log).

Hence A too has at most 12 liftable invariants against 13 required.
This argument compares the actual image with freeness at the origin;
it is not a test of strict closure on physical waves. Additional
rows can change X and the required count.
