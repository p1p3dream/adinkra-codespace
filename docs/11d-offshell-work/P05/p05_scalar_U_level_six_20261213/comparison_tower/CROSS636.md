# Height 13: the shared rank-one channels

Use [CROWN62807](CROWN62807.md), [W-CROWN](W-CROWN.md) and
[FREE-63467](FREE-63467.md), with one W=3311, one Z=3111 and
s copies of S=1111 at the top. Put p=2+s. Write b for the
surpluses at 4000,4200,4220,4222,4400,4420,4422 in order,
u1 through u4 for capacities at the four positive form degrees.
D_j denotes the dual kernel, U_j the forward transpose image.
Edge inclusions use [ADJACENT-BLOCKS](ADJACENT-BLOCKS.md).

## Keeping only the necessary hypotheses

For b=(a,0,1,1,0,0,0), a>=0, s=0, require u2+u3+u4>=7.
The 62567 argument needs no restriction on a. Tight 4200 has
zero D by the joint axis test, so U4200=0 implies D2=0.
D3=0 by W-CROWN, and u4>=2 by its loop. At total six the
three counts equal two, U3=0 gives D4=0 and W misses all three
low channels. Only 4220 and 4222 remain on W; the
[two-column test](ten_w48.log) is full. This covers
[63711](ten_wall63711.log). At a=0 also require
u1+u2+u3+u4>=8. Otherwise u1=0 and D1 is the full Z line,
forcing Z in U2, so u2>=3. Hence (u2,u3,u4)=(3,2,2);
again W misses all three since U2 is pure Z. This excludes
[63523](ten_wall63523.log).

For b=(a,1,1,0,1,0,0), a>=1, apply the a=1 rows of the same
references unchanged. Extra 4000 slots cannot yield a second
first image on the single Z, and W does not feed 4000.
The singlet still forces Z to use 4000, the 27 forces W to
use 4400, and 4222,4420,4422 remain absent forward. This covers
[63492](ten_wall63492.log). W needs two of G2,G3,G4 by
[mask 88](ten_w88.log).

If u3=2 the dual is already injective on W+Z by the
[restricted columns](ten_swz_low.log), so U3=0 and D2=0.
W needs G2. Hence rank X2 >= dim D1 + 1 by the 1-2 edge:
the D1 contributions read no W. Every S line needs G1,
since it misses G3, hence G0, and needs at least three grades
by [THREE-KERNELS](../compensator/THREE-KERNELS.md).
Thus rank X1>=s. Adding rank Y2=p and rank Y1=p-1-dim D1
gives **u1+u2>=2p+s**. This excludes [63734](ten_wall63734.log).
The search waives this last implication for u3>2 by adding
(u3-2) times two plus the inventory upper bound on s, using
the unconditional u1+u2>=2p-2.

## The simultaneous return

For the second family at s=0 impose

    u1 + 2u2 + u3 + 10u4 >= 31.

Indeed u4>=2 and u2,u3>=2. A violation needs u4=2,
D4=0 by the edge from U4222=0 and hence X4=0.
D2=D3=0 by CROWN62807 and W-CROWN. W needs both G2 and G3,
so u2,u3>=3. Also u1+u2>=4 by FREE-63467, forcing
(1,3,3,2). D1 is zero: otherwise its Z line and a functional
reading W would both be in U2 of dimension at most one.
Thus X1=0. At 4200 and 4220 the dual kernels vanish by the
joint axis test and W-CROWN, so the forward ranks there
are also at most one.

Apply the differentiated square to the **whole** Z+W top.
Write A for H X, retaining both label slots, B for conjugation
summed over the nine unit gammas as in [SIX-GRID](SIX-GRID.md).
A-I is skew in the labels, so its B eigenvalues are 5 and -3:

    (B^2 - 2B - 15) A = 48 I.

At each of 2200,2220,4200,4220 the two-by-two block of A has
rank at most one since it factors through one forward copy.
Only 4000 for Z and 4400 for W may contribute further.
Use real orthogonal isotypic identifications. On a diagonal
species B_ij is the squared block norm divided by dim i.
On cross maps the coefficient is a signed square root of
the product of the two diagonal-species coefficients:
the vector intertwiners between the same i,j occur once, so
the two blocks are proportional and the cross inner product
has that magnitude. The reverse species order has the same
matrix by transpose. Reversing i,j rescales by dim i / dim j.

The [reader](ten_cross636.rs) takes the Z and W norms from
[ladder](ten_ladder.log) and [grid](ten_grid.log), checking
row sums. Index the common channels by 0..5 in order
2200,2220,2222,4200,4220,4222. Switching signs of basis
identifications normalizes tree edges 01,12,03,34,45.
The two loops 22,55 and edges 14,25 leave sixteen choices.
We can reduce at a prime above 1009: the square roots reduce
to the enumerated signs, with all dimension and norm
denominators units.

Here is why this works even for solutions with denominators.
Use the pivot equations only, lifting the unit solves to the
local ring. The [reductions](ten_cross636.log) on the four
shared columns followed by the species-specific column are

    Z = (-521t,16-488t,-6t,t,16),   W = (725,296,731,723,812).

Thus W is fixed and Z is at most affine in t over the local
ring. The homogeneous cross columns are full except for
mask 1, where the first three unit pivots give multiples of
a common vector l reducing to (-544,-754,-189,1).
The full cases have both cross maps zero and are covered
by setting the product u of the two cross parameters to zero.
The four necessary equations Z_i W_i = l_i^2 u are **linear**
in (t,u). The fourth gives u=723t after reduction and the
first forces t=0 by a unit pivot. Thus any characteristic-zero
solution has t,u integral at this prime, including when the
individual cross parameters need not be integral. The second
equation reduces to 16 times 296 = 0, impossible. This excludes
[63612](ten_wall63612.log), not by mere finite-field emptiness.

The final [height-13 search](ten_p13t.rs) uses only these
additional rows over FREE-63467. [219 nodes](ten_p13t.log)
leave 63796 as the next price.
