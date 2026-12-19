# The 302016 really loses generic rank

Compare [TWO-FLIPS](TWO-FLIPS.md). For the one-flip output 302016,
with no other output, the analogue of that kernel equality is **false**.
At generic non-null momentum the extra kernel relative to G has
dimension **68804 times 65536 = 4509138944** in the regular theta
calculation. This is not a conclusion about freeness at zero.

## Reduction at non-null momentum

Use the hypotheses and point convention of TWO-FLIPS. Work over the
complexified field, parity-axis momentum. The spin stabilizer is D5.
The operators c act on the regular theta space as 65536 copies of
a 65536-dimensional simple F. Indeed the regular module identification
is triangular on the filled exterior vector. The opposite charge
factor is omitted below. The Cartan complex has no generic ghost-four
cohomology by the [section comparison](../../p05_full32_cartan_artinian_equation_surplus-20261203.md);
hence **all** Cartan quartics w with c(x)w(x)=0 belong to im G.

On this kernel, the additional condition of vanishing of the one-flip
projection is precisely

    c(y) w(x) = 0 for every y in E_x = gamma(V) x,

at every pure Cartan point x. Indeed at the full mask the space E_x
is the line and its five one-flips. The alternating highest tensor
x_i tensor x^4 - x tensor x^3 x_i for the last missing mode is
highest of doubled weight 55553. Its value is (5/4)c_i w by
differentiating the cycle identity. Transport under rotations and
irreducibility prove both implications. No p-dependent rotation
of w is assumed.

## A complete pencil for highest vectors

In the exterior spin model take the *point* x(t) = empty - t {5}.
This lies in the orbit by short-root exponentiation. Its fourth
power has five coefficients of t^h, h=0,...,4. These are D5 lowest
vectors of doubled weights (-4,-4,-4,-4,2h-4): adjacent moves to the
right and last-pair deletion kill them. They generate the five
distinct constituents of B_4 dual by the interlacing of
[CARTAN-MOVING](CARTAN-MOVING.md). Keep the signed binomial coefficients
inside the vectors, not as multipliers of the following equations.

A D5 highest tensor of doubled weight u is a map from B_4 dual to F
intertwining the positive nilpotent algebra and shifting weights by u.
Consequently its values v_h on the five lowest vectors determine it
and have precisely the following constraints before imposing c:

* weight u+(-4,-4,-4,-4,2h-4);
* first three simple raises kill v_h;
* the fourth raise to power h+1 and the pair raise to power 5-h kill v_h.

For sufficiency, the cyclic presentation of a lowest weight module
over the raising algebra has just these simple string relations.
One proof is to quotient the lowest Verma module by the corresponding
singular vectors. The simple raises are locally nilpotent there by
commuting through words using locally nilpotent adjoints; the lowers
are locally nilpotent by the weight bound. Thus weights are Weyl
stable by the simple rank-one strings, and are bounded since they
also lie above the lowest weight in the root order. Weight spaces are
finite. Complete reducibility and cyclicity at the one-dimensional
lowest weight give the asserted presentation.

On this pencil E_x is spanned by the empty and fifth masks and

    {j} - t {j,5},    j=1,...,4.

Fifth annihilation and creation span the two fixed vectors. Ordinary
creation in mode j, not the short-root generator with parity, gives
the displayed minus from the chosen negative pencil parameter.
Thus impose c(empty)v_h=c({5})v_h=0, and

    c({j})v_h - c({j,5})v_(h-1) = 0,       0 <= h <= 5

with endpoints outside 0 through 4 zero. These constraints suffice
on **highest tensors**. The positive D5 unipotent group fixes such a
tensor and preserves the fixed non-null momentum. Its translates of
the pencil are dense on the projective Cartan variety: at t nonzero
ten positive pair creations have independent two-bit parts, four
positive adjacent or longer replacements of 5 by j supply the four
other one-bit directions, and t supplies the fifth. These 15 tangent
directions are independent modulo x(t), reaching the dimension 15.
The equations are polynomial and equivariant, hence hold everywhere.

## Exact count and independent lower control

Take F to be the exterior algebra on the sixteen even spin masks.
An even mask acts by creation; an odd mask acts by contraction on
its complement with the skew-volume sign (-1) to the number of
occupied odd-numbered modes (numbering 1,...,5). A common scale of
all annihilators is immaterial by rescaling exterior degree. This
sign follows from the exterior shuffle and reversal in LAST1144:
the parity-axis symmetric form pairs an odd mask against its even
complement by the skew sign. Simple adjacent replacements and last
pair creation act on the sixteen letters with positive coefficient,
then by the exterior derivation rule. There is no determinant twist
for the semisimple group.

[First reader](pencil.rs) uses direct Clifford rows, ordinary repeated
raises and modular elimination at 65521, giving a rational upper
bound [table](pencil.log). [Second reader](pencil_exact.rs) reverses
the sixteen exterior letters, solves the two-term signed graph first,
then imposes divided powers by choosing disjoint moving letters and
reduces integer columns by gcds. The 6116 variables leave 260 signed
components before the simple strings. All multiplicities agree
[exactly](pencil_exact.log), including absent weights. Weighting the
29 surviving types by D5 dimensions gives 68804. For the full regular
source the image rank of this second row is therefore

    (4224-462+32-1) 65536^2 - (2+68804) 65536 = 16286301683712.

Here 2 simple copies are generic Cartan H^3, not part of the extra
kernel. The count uses generic exactness through degree two.

A separate lower control needs no highest-string elimination. The
six-dimensional space E_x is totally isotropic for the c bracket
by the same bit-count as in TWO-FLIPS. Its volume maps x^4 linearly
to exterior power six of the spinor: at the full mask wedge that
mask with its five neighbours. This is highest (adjacent raises
give repeats, the short raise likewise) and has doubled weight
(4,4,4,4,4). Hence the equivariant map exists on B_4 dual and
transports the volume everywhere. The product of the six c letters
on a constant simple spinor gives a quartic in the required kernel.

[Control](one_flip.rs) enumerates highest monomials in the exterior
powers of the even half-spin. Upward closed subsets give distinct
highest weights within each degree and the dimensions exhaust each
binomial coefficient. Apply the six-letter product on the pencil.
The empty mask must be absent from the monomial, mask 15 present;
for each j one must be able to remove the complement of {j} or
insert {j,5}. These operations use distinct modes so nonzero terms
cannot cancel. The h-th pencil coefficient shifts exterior degree
by 2h-4. Thus its joint kernel over all h and D5 translates is
graded; there is no cancellation between equal types at different
degrees. Density as above gives exact rank 64874 on this product
family [log](one_flip.log). The missing 3930 simple coordinates in
the full kernel cannot be dropped by assuming generation by volumes.

These tests concern the generic fibre only. In particular a smaller
generic rank is not a smaller free covariant quotient at the origin.
Build all three readers with Rust edition 2021, optimization and
overflow checks; the exact reader compares to pencil.log.
