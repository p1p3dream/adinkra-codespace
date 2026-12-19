# A second height cuts the five-type list to two

Under [FREE-DELETION](FREE-DELETION.md) and continuing [FORM-TOPS](FORM-TOPS.md),
the list (15,14,8,7,1) is impossible at **all multiplicities**.
The proof uses neither a grading nor a bound on momentum order.

## Change of height

Use the sum of the first three doubled weights. Write A for the
three of SL(3), S for the four of Spin(5), V for its vector 5.
The maximum height is 20, with top T and next space U as follows:

    T = A x S0,    S0 = V x E,     dim E = t > 0,
    P = (A x S) x T,    U = P + z (exterior^2 A x S).

Here t is the shared multiplicity of 15,14 and z that of 8.
Indeed the massive simple has top at 12 and its next piece is
A x S: fill every positive-height mode in the half-spinor exterior
model and flip one unit-height occupation. The top first three
coordinates are (4,4,4). At the top of X, 15 and 14 supply (4,2,2)
times the four-vector and scalar of Spin(4), giving V on extension.
Only 8 supplies the next layer (3,3,1) times both half-spinors.
All other weights in each type differ in height by even integers.
Equivalently [restrict](ten_three_face.rs) the whole B5 character:
off-Levi negative roots drop height by at least two.
[Log](ten_three_face.log) checks this also for the two higher lists.

## The zero-surplus piece

Let X denote grade -1 charges (label A x S), Y grade +1. At this
top the usual [mixed derivative](../compensator/TRANSVERSE-JET.md)
works for five transverse directions: both orderings with Y first
vanish, and gamma acts on S only. For two lowering labels a x s,
b x u the translation is proportional to

    (a wedge b) Omega(s,u)

with Omega nondegenerate alternating. A momentum derivative pairing
with this bivector gives a returning operator of grade +1. In
particular any label q with nonzero square symbol acts injectively
on T and every cycle in U is hit from T: differentiate X(q)^2
along that momentum. These exact identities are on the free quotient.
On the indexed dual use transposed Y at the same two indices, dualizing
A, with the same argument. [Exterior frame](ten_three_control.rs)
checks the brackets including the opposite half, even matrix units
and wrong-axis controls [here](ten_three_control.log).

Inside P take the symmetric A-pair. There is no surplus anywhere in
this block. Write X:P -> U and Y:U -> P for the joint actions.
Since YX=0, dim im Y <= dim ker X there. The mixed derivatives
send ker X into im Y by every transverse gamma. Any invertible one
gives equality. Even products generate End(S), hence ker X on the
block is

    Sym^2 A x S x V x D

for some subspace D of E, by equivariance. If D=0 then Y has
zero image on this block and transposed Y has full kernel there.
Thus on one of the two sides there is such a D of positive dimension.
Work on that side with D the **entire** missing symmetric multiplicity.

## Too many cycles for one plane

Take independent a,b in A. For d in V x D, X(a,s)(a x d) = 0 for
every s. The map S x V x D -> U given by

    s x d |-> X(a,s)(b x d)

is injective. Differentiate the bracket of X(b,u) and X(a,s)
on b x d in the a wedge b direction. The only surviving term is
the derivative of X(b,u) on the displayed output: X(b,u) kills
the input and both returning operators vanish on top. Thus one
reads Omega(s,u) times b x d up to a fixed nonzero factor. Vary u.

The whole image is killed by X(b,u) by anticommutation, and by
X(a,u) too since X(a,s)(b x d) = -X(b,s)(a x d). Consequently
for q = a x s + b x u with Omega(s,u) nonzero, all these cycles
are hit from T. But the projection of X(q) to the symmetric sector
kills a top vector only if that vector belongs to A x V x D:
modulo D the joint symmetric map is injective and multiplication
by q in the A variable has zero kernel (contract the S label with
a functional nonzero on q to get multiplication by a linear form).
The cycles lie wholly in the alternating sector. Thus they need
at least 4*5 dim D preimage dimensions where at most 3*5 dim D
exist. This contradiction is independent of the number z of extras.

For (45,44,28,27,8) and (45,44,28,27,18), height 22 instead gives
Sym^2 A x V on each top copy, plus exterior^2 A times a scalar
for each 18. The same zero-surplus argument applies to Sym^3 A,
but X(a,s) killing a^2 does not imply it kills ab. The last cycle
argument does not transfer. Neither those lists nor larger supports
are decided here.
