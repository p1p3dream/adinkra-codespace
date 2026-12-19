# A charge on the reference distinguishes the two bottom lines

Use precisely the [Ward assumptions and notation](PURE-CHARGE.md).
The origin form is neutral and perfect after factoring out its radical W.
Two consequences:

1. **At every size**, H(K) cannot have a reciprocal total-height character.
   This condition concerns the comparison kernel, not the physical wave.
2. The vacuum size k must be at least 36, hence h(K) >= 2304,
   h(M) >= 2226 and h(A) >= 1885. These are lower bounds for the homology
   of one complex charge, not bounds on the number of propagating states.

## 1. Detect the arrow by evaluation, without a choice of primitive

Use the literal reference at zero: d = lambda dot partial_theta,
N0 = coker(d from pure-spinor degree 2 to 3), Q_x = contraction in
the empty-word spinor direction x. Write y for the top word and
Q_y for its contraction. Use unsuspended contractions on this term.
An overall sign on a charge changes neither rank nor stability.

Let beta be the symmetric vector bilinear for the parity Clifford
generator. Thus beta(x,x)=0, beta(x,y) is a unit and beta(lambda,lambda)
is zero in the reference ring. Set

    l = lambda_empty,   e = theta_empty,   h = beta(x,theta),
    v = beta(lambda,theta),    v' = v + d(e h),    Y = l^2 e v'.

Here e is the ODD coordinate indexed by mask 0, not the unit.
Q_x e=1, d e=l, Q_x h=0. Thus d v'=0 and Q_x v'=d h - d h=0.
In particular Q_x Y=l^2 v'=d(l e v'), so Y gives a class.
Since Q_y e=0 and d(e h)=l h-e d h,

    Q_y Y = -l^2 e (beta(lambda,y)+l beta(x,y)).

F(Z) = (Q_x Z)|_(lambda=x) kills d-images and Q_x-boundaries,
since d at that point equals Q_x. But F(Q_y Y) = -2 beta(x,y).
The [integer check](descent.log) includes the opposite-sign mutation.
The coordinate l and e each have weight -X, and v' has weight zero.
Thus Q_y takes height -15 onto -20 in H(N), since each space has
dimension one. These are totals over all five coordinates.

The comparison connecting map anticommutes with Q_y up to the suspension
sign. Hence if D[-10]=0 then D[-15]=0. Here and below brackets denote
height multiplicities. For the contrast C_j=H(K)[j]-H(K)[-j], the
two exact sequences in PURE-CHARGE give

    C_20=1-D[-15],    C_15=1-D[-15]-D[-10],    C_16=0.

There is no -16 reference term or -11 or -16 connecting image. The
allowed pairs at 20 and 15 are contained in (1,1),(1,0),(0,-1).
In particular (0,0) is impossible. This argument does not require k
to be minimal. Nor does it require K itself to carry a kinetic form.

## 2. A small branching check with arbitrary mixing

For k <= 34 the only SL5 types are 1,F,G,T,U,15,dual 15,24, where F
is the five, G its dual, T its exterior square, U the dual of T.
[Enumeration](branches.rs) uses Weyl dimension and monotonicity (even
three times any fundamental exceeds 34). On the ray with first triple
fixed, denote (3,1) by B and (1,2) by L for SL3 x SL2. Then

    F=B+L,   G=B*+L,   T=B*+B L+1,   U=B+B* L+1.
    15=6+B L+Sym^2 L,   24=1+8+Sym^2 L+B L+B* L.

The stable vacuum is (2+B+B*) times a smooth multiplicity space of
size at most four. A 3 or dual in this latter space would require both
an 8 and a 6 or dual in P, costing at least 24+15. An SL2 type of
size >=3 would require its product with B, absent. Thus only singlets
and doublets need be considered.

No page differential can connect two copies of the same SL5 type,
even with different central shifts. Modulo common shifts and dividing
by two, the difference has two-block step r, hence 2r must be zero
modulo 5 by the SL5 weight lattice class. The spread of any difference
within these types is at most four in these units. This reasoning
continues on subquotients: a later arrow needs a pair of actual weights.
For any fixed SL3 x SL2 type each cancellation therefore uses two
different SL5 sources. Equivalently group the weight spaces first;
where types overlap use the fact that a weight belonging to the
dominant inventory cannot pair with *any* weight of that inventory.
The number consumed from one inventory cannot exceed the sum of all
others. One can see this also by tracking its subspace on successive
pages: each rank-one cancellation removes at most one dimension
from a subspace whose differential has zero intersection with it.
For clarity, track the sum of weight spaces in its support, within
the given isotypic multiplicity. The central ray grading
(last-two sum divided by two) shifts by one and the full weights
shift by the stated d_r, so no cancellation internal to that support
is possible. The Cartan splits the multiplicity using highest vectors.

The [list](branches.log) is deliberately a superset. It leaves the
12 case, twice its inventory at 24, and ten possibilities each
containing exactly one T, one U and a single smooth doublet. None of
those ten inventories contains a 15 or dual 15 (which otherwise share
their central residues).

## 3. Excluding the doublet without bounding the centre by hand

Write P(u) for the height polynomial. Since the Fock factor
f=(1+u^5)(1+u^3)^5 is reciprocal about 10,

    H(K)(u)-H(K)(1/u) = f(u) J(u),
    J(u)=P(u)-u^(-20)P(1/u).

The left side vanishes outside [-20,20] by the Ward equation. The
constant and leading coefficients of f are one, so J is supported
in [-20,0]. This is a constraint on the difference, not on all of P.

The T weights are tX+2e_i+2e_j and the U weights rX-2e_i-2e_j.
Only these supply B L and B* L, which must survive. On the last-two
sum divided by two, their degrees are t+1 and r-1. In the relative
exterior algebra the extra three directions are the contractions
on the first triple (weights X+2e_i as derivative operators), giving
B in degree 1 and B* in degree 2. Thus r=t+3. The total heights
of T,U are 5t+4 and 5t+11. Their residues mod 5 occur nowhere else.
Each contributes ten times at its one height. They cannot cancel under reflection about -10, since their sum is
10t+15, never -20 for integral t. Both heights must therefore lie
in [-20,0], forcing t=-4 or -3.

The coefficient at 16 in f J is J[-4]+5 J[-1]. For t=-4 it is
-10, for t=-3 it is +10. Both contradict C_16=0. No estimate on
the other central shifts is involved.

## 4. Excluding the doubled inventory

At k=24 only two smooth singlets remain, and all four L slots from
two F and two G disappear. The B and B* slots persist. The central
degrees on the ray therefore give exactly two shifted copies of the
12-slot character: for each smooth singlet at last-two half-height z,
the singlets occur at z,z+3, the B at z+1, the B* at z+2. This fixes
the full shifts of F,G and both singlets without ever asserting a
splitting of modules. For one packet with s=z+1 the extreme total
heights of H(K) are 5s-5 and 5s+30; its reflected packet has shift
-5-s.

If either packet reaches outside [-20,20], its opposite extreme must
be present, forcing the two packets to be mutual reflections, already
excluded. Otherwise s is -3 or -2 for each packet. Each gives C_20
equal to -1 or +1 and C_15 zero. No sum is allowed by section 1.
Together with the prior exclusion at 12 and evenness this proves
the bounds: h(K) >= 36*64, h(M) >= h(K)-78 and h(A) >= h(M)-341
from the two exact sequences. [Checks](mirror.log), [verifier](verify-mirror.sh).
No claim of a construction at equality, a universal obstruction to
actions, or a decision of strict off-shell irreducibility is made.
