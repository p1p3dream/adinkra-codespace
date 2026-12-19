# The missing four-form costs another 3311

Use the characteristic-zero strict free quotient and notation of
[FREE-62185](FREE-62185.md). This argument excludes its displayed
62185 boundary. It is a necessary test, not a construction.

Let Wj be height 16-j. Suppose the **raw** counts through W3
are the ones in [the first table](ten_wall62185.log), and
raw12(G3,G4)=(4,5), with no condition on the remaining rows.
Then **raw11(3311) >= 12**. In actual layers the hypothesis is:

    W0 = 1, W1 = 2S,
    W2 = 1 + V + 3G2 + 3G3 + G4,
    W3 = 4S + 6Z + 6W + 2V3,
    W4 has 8 G3 and 9 G4.

Here V=9, S=16, Z=3111, W=3311 and V3=3331. The form counts
add the vector products with the raw height-14 forms (including
V times G4 contributing G4). The desired actual W count at W5
is 24: raw13 contributes 4+6+2 through Z,W,V3, and neither
Sym2 V times S nor the top adds W. See the
[weight calculation](ten_profile62185.rs) and [table](ten_profile62185.log).
The full exterior character in that table is a comparison only.

## Depth and a new forward vector

Write A_i for the exterior powers of S. At the origin use X,Y
lowering and raising, and D=Y^t on the indexed dual. At depth j
use X^(k-j) Wj in Wk. Retain all Y labels: Y^(j+1) is zero,
and Y^j reads the tensor product of the pure X^(k-j) image
with the dual of the pure D^j image, by anticommutation and
transposition. Use sections for these readings. Distinct depths
give independent copies. Through W3 the two pure maps are
injective and the depth dimensions exhaust every layer, on
both sides, as in FREE-62185. Thus there ker Y is the pure X
image and ker X^t is the pure D image.

Both pure fourth images see 4000,4200,4222,4400 by
[LONGITUDINAL44](LONGITUDINAL44.md), [FREE-56223](FREE-56223.md),
[FREE-58761](FREE-58761.md), [FREE-54860](FREE-54860.md):
height 14 contains only forms, so no correction reaches those
types. D^4 also sees G4 by FREE-62185. On G4 the W4 depths
1,2,3,4 cost 2+4+2+1=9, so X^4 on G4 is zero.

At W5 the W multiplicities at depths 1,2,3,4 are
**3,7,7,4**. In the outside products W occurs through
4200,4222,4400 and, on the D side only, G4. The inside
products are A2 times A3 in both orders. All 21 are in X W4.

Choose an equivariant section r:S -> W1 with Y(a)r(s)=(a,s)t,
t the scalar top. Use g in G4 inside A4. Then

    X(g)r(s) lies in ker Y,
    E_i X(g)r(s) = ± X(interior(gamma_i s) g)t

up to a fixed nonzero normalization. Indeed E raises by two,
kills r, and replaces one X by Y(gamma_i a); moving Y to the
section gives the alternating deletion signs. The first
assertion uses X(g)t=0. The second expression is nonzero on
the W input by the explicit test below. This is a **22nd**
forward copy independent of the positive depths, even though
the pure G4 is missing.

## The dual comparison

D^5 on W is nonzero. The top length-13 reading is dual by
volume to a highest three-vector f in the positive Spin(7)
eight, as in FREE-62185. The first-coordinate -3 slice of W
in A5 lies in Alt4 S- times S+. Contracting its first factor
spans all of S+ by irreducibility. If wedging every such blade
against f gave zero, that eight would lie in the kernel of
wedging with f, of dimension at most three. Also the W in
S times G4 maps nontrivially to this W in A5 by the test below.
D^5 annihilates X W4 by height.

On G3 the space X W3 has at most 7 copies. Indeed W3 is spanned
by the depth sections. Applying X gives at most the two borders
(2 each) and middle (3); A4 has no G3. Thus choose a nonzero
z:G3 -> W4* killed by X^t. D z annihilates X W4 as well.
If W5 has at most 23 copies of W, the annihilator has at most
one. On the W **input** of S times G3, D z must therefore be
proportional to D^5 of the dual top, possibly zero.

Let E* be the transpose of the opposite root F. Since [F,X]=0,
E* z is in ker X^t on W2*, exactly D^2 of the dual top. The
only intertwiner from V times G3 to A2 is contraction to G2.
For any fixed input sum s_i tensor g_i in W, apply E* to the
**whole** vector sum D(s_i)z(g_i). The right side D^5 is
killed because [E*,D] is of X^t type, and the commutator
also kills z. Hence sum D(s_i)(E* z)(g_i)=0. The contraction
followed by D is nonzero on this input type by the second
axis test. Thus E* z=0. No projection is interchanged with a
root operator.

## Coefficients and the occupied-slot contradiction

Use the mask model of [the axis test](ten_e62185.rs).
Axes 0..3 create, 4..7 annihilate, 8 acts by parity. The
spin pairing matches complements with sign from mask 10.
The two-blade is the Clifford commutator converted to an
exterior tensor using that pairing. For a four-blade sum
the three signed pair partitions, wedging their two-blades.
Take mask 15 times form 01 and apply gamma wedge once and
twice to embed the highest W into S times G3 and S times G4.
The code checks EC eigenvalues 5 and 8. At axis 8 the two
[readings](ten_e62185.log) at exterior mask 34944 (7,11,15)
are 16 and 2. In the first, the five contributions in printed
order are 32,-16,-16,8,8. In the second only (15,259) survives.
[Wedging instead](ten_five62185.log) gives -160 at mask 26760.
All three tests need only nonvanishing.

Now z is killed by X^t and all E*. The [head argument](SEVEN-D1.md)
leaves only positive letters, highest head height three, hence
length nine. The putative proportionality is an occupied V2
relation on this G3 tensor and the G4 tensor of D^4 of the
dual top. The latter is not a free variable. At a 3333 head it
is zero. At a 3111 head it is obtained by splitting off four
of the thirteen slots, projecting these to G4. This gives
one possible direction per head copy. Different nonzero
intertwiner normalizations are absorbed into the proportionality.

[Reader](ten_spare92r.rs): solve the four highest equations on
Alt9 S times (G3+G4). For the G4 coefficient at form mask 15,
use the length-13 highest line and the signed pair partition
just described, with the two opposite null annihilators per
pair. The three shuffles are the form axes, the four selected
letters into two pairs, and the four versus remaining nine.
The specified component is nonzero; the code solves for its
lift and verifies the remaining columns are pure G3. Delete
an occupied mask bit with its exterior sign, project to V2
by the source EC polynomial and contract to degree two.
[Modulo 65521](ten_spare92r.log) the unrestricted 19 and 12
columns become 10 and 5 and both restricted kernels are zero.
[Reverse reader](ten_spare92rev.rs) changes pivot and block
orders, contracts before projecting at degree two, and gives
[10/10 and 5/5 modulo 1009](ten_spare92rev.log).

These are full column tests: a rational solution can be scaled
to a primitive integral one, including its free coefficient of
the actual G4 direction. The length-13 line has a nonzero
reduction and so does its four-slot projection at either prime;
the test includes every reduced highest tensor with this
component. Thus both head readings of z vanish, a contradiction
to joint injectivity. Without the G4 restriction the
[nullities 2 and 1](ten_spare92p.log) do not prove this result.
