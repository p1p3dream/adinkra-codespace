# The pure 36960 row detects the full Cartan image

On the germ and in the coordinates of [CARTAN-COORDINATES](CARTAN-COORDINATES.md)
let G be D3 projected to the quartic Cartan coefficient. The single
36960 output of slope **1:-1** has the **same kernel as G**. Thus its
image is nonfree by [ORBIT-CUT](ORBIT-CUT.md), and the reductions
there described for a family containing 274560 now also hold whenever
this 36960 line is in the output span. This includes the simultaneous
36960 plane, but in the plane there remains the extra 17160 equation.
It does not decide a general slope or prove the plane nonfree.

## A sufficient generic test

Work at a non-null parity momentum in the complexified field.
It suffices to prove that there is no nonzero theta-valued Cartan
quartic w satisfying the two conditions

    D4 w = 0 on the Cartan ring,
    P (c tensor w) = 0,

where P is row36960_0 minus row36960_1. Indeed w=Gf satisfies the
first by the Cartan complex. Non-null rank is generic by covariance
and theta scaling, and all targets are torsion-free. Equality of
generic kernels then implies equality over the base. No inverse of
a differential operator is asserted. Write the regular Clifford
module as copies of a single 65536-dimensional F as in
[PENCIL](PENCIL.md); it suffices to test one copy. The common
kernel is Spin(10)-stable. A nonzero kernel has a highest vector.

## Point convention and five values

Use spinor points e_a, masks on five modes starting at zero. The
skew volume identification sends e_a to s(a) times the coordinate
functional at 31-a, with s(a)=(-1)^popcount(a AND 21). Indeed the
shuffle sign and d(d+1)/2 combine to the sum of occupied positions
plus d, where d is the mask size. The signed conversion applies on
all five slots of the original row: complement every label, multiply
by s on each new label and sort the last four. This is a lowest
tensor in spinor points times cartan-quartic dual. A quartic
coefficient is a value on a sorted monomial, not its coefficient
in a polynomial expansion with multinomial factors.

The evaluation at e_a is c(a)=s(a)c_(31-a) in the original labels.
For parity momentum t the opposite labels have bracket
2t (-1)^popcount(a AND 10) after conversion. Choose t=-1/2.
Use the even masks as exterior creators with the odd masks acting
by contraction at the complement, signed by s(odd). The adjacent
raises replace bits 10 by 01 (the higher occupied bit moves left
toward the lower index). The fifth D5 raise creates the last pair.
All have positive point coefficients; on F apply the exterior
derivation rule. In particular, a degree change of a word is not
replaced by a scalar occupation approximation.

By [the lowest probes](PENCIL.md), use the coefficients q_h of
(e_0+z e_16)^4 for h=0,...,4. In the monomial-dual convention each
q_h has entry one on its one sorted word. The five lowest weights
are (-4,-4,-4,-4,2h-4) doubled. A highest w of dominant weight u
is determined by v_h = w(q_h) in F at weight u+wt(q_h), since the
five vectors generate and w intertwines the positive raises.
Necessary string conditions are powers 1,1,1,h+1,5-h killing v_h.
The Cartan cycle implies the six coefficients of

    (c(0)+z c(16)) sum_h z^h v_h = 0.

These are only necessary equations, so neither a sufficiency
assertion about the strings nor orbit density is needed for exclusion.

## Eight actual tests of the second condition

Apply B5 positive words to the converted row (adjacent moves plus
creation in the last mode). Use the first two first-four grades,
stopping after one crossing from mode 4 into 3. The 118 independent
rows include 110 spanned by D5 raises in this range. Take the eight
complementary representatives. Only the fact that they are actual
output tests is essential. No inference requires their completeness.

Express their quartic slots in words of D5 raises on q_h. The word
bank uses only quartic terms with at most four occupied positions
in total among the first four modes. There are 1690 independent
words used as a coordinate system. The coefficient of a raise in
the monomial-dual basis counts equal **new** letters, separately
from the distinguished slot. For each test the reconstructed
expansion is verified over the integers after clearing denominators
against the original signed B5 word on all slots. Thus the eight
additional constraints on v_h are the literal sums of

    coefficient times c(a) E_word v_h.

Every denominator is a unit at the test prime. A fixed small-prime
trial did not recover all rational word coefficients and is not used.

## Results

[Even construction](cartan36960.rs) at 2147483647:
[log](cartan36960.log). [Opposite polarization](alt36960.rs)
at 1000000007: [log](alt36960.log). The second implementation
uses the same mathematical reduction and elimination code, but
reverses pivot and root order, constructs different words, makes
odd masks creators, and checks 5920 Clifford and covariance
identities. Both give:

| quantity | value |
|---|---:|
| dominant weights considered | 382 |
| scalar unknowns across their five-value systems | 31699 |
| total nullity after strings and cycle | 2002 |
| dimension weighted by Weyl dimensions at that stage | 248578046 |
| nullity after the eight tests | **0** |

The dimension check is (4224-462+32-1) times 65536 minus two,
as independently expected for im G per simple. It is not needed
as a premise of the zero-kernel test. The finite-field computation
uses the entire nullspace of the first necessary system, not a
sample of its columns. Full column rank of the combined system
over either prime proves injectivity in characteristic zero.
Use Rust edition 2021, -O and overflow checks on. No wave or
physical site is evaluated.
