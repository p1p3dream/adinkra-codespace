# Exclusion at every multiplicity for a transverse spinor family

Under the [same strict free-deletion hypotheses](FREE-DELETION.md),
let the character at non-null momentum be F tensor X, where F is
the Clifford simple. **No nonzero deletion has**

    X = a · (10 tensor (16 + 16*)) + b · 1

for any nonnegative integers a,b. The labels here are transverse
Spin(10) representations. The 320-dimensional product is not the
Spin(11) 320. This is not a claim about arbitrary extra summands.

## A signed character constraint

By [linearity of the branching prices](ten_family.log), writing
m for multiplicity in the Spin(11) vertex,

    type      1   V   55  165 330 462  S   320
    m         0   b   0   b   a   0    b    a.

The arrow from S to V is an isomorphism of multiplicity spaces
by VECTOR615. Use it to identify them. The three loop equations
in LOOPS651 apply without change to matrices: for each j=1,3,4
the product U_j W_j is zero, where W_j goes from S to j-forms
and U_j back. In particular U_1=0. The ordered invariant word f0
on S vanishes since each return vanishes. It vanishes on V
by commutation and surjectivity. Therefore the vector-row
derivation of TRANSFER661 applies **as matrices**: the diagonal
S block of the derivative L along unit p is

    -(9/11) I_b tensor gamma(p).

Fix the sign of p so that the weight (1,1,1,1,1) in S has
gamma(p) eigenvalue +1. Thus the positive charge space consists
of weights with an odd number of positive coordinates. It is
the creating space because [f,Q_s]=Q_{gamma(p)s} on the unit
axis. These are exactly the odd-popcount masks of
[the forward calculation](ten_pf640.rs), where a set bit means
a positive coordinate. In the Pfaffian inversion normalize the
vector operator on S by its value +1 at this highest weight;
its sign is then fixed, not a free choice. Reversing p reverses
both the trace and the eigenvalue used for normalization.

Consequently the signed numerator from [the forward traces](ten_pf640.log)
must be -9b. The rows (a,b)=(2,0),(2,1) give 48 and 3, respectively;
the [opposite computation](ten_pf640_alt.log) gives the negatives.
By linearity of the traces even on virtual characters,

    24a - 45b = -9b,     i.e. 2a = 3b.

In particular b=0 is impossible unless a=0.

## A local multiplicity inequality incompatible with that ratio

More generally suppose m(1)=m(55)=m(462)=0 and m(S)=m(V)=b.
The preceding matrix argument up to L still holds. We show

    m(165) >= b,       m(165) + m(330) >= 3b.

Retain the ordered derivative A_s B_t + B_s A_t of the charge
product on the S diagonal, with B_s the charge derivative. Use
the Clifford columns of SPIN-JET517, indexed from zero:

    i            0   1   2   3   4   5   6   7
    outer size   0   2   3   3   4   4   2   5
    contains p   n   y   y   n   y   n   n   y

For a word I the inner size is that of I xor p. Let q_i be the
b by b coefficient matrices. The output of A_s B_t factors through
U_j for outer size j, while B_s A_t uses W_j for inner size j.
There are no other channels: the derivative contributes a vector
index, hence wedge or contraction on the available form degrees,
and U_1=0. Fixed signs from reordering are absorbed into each q_i.

Impose the symmetrized derivative bracket and contract the ordered
expression by J inverse divided by four to get L. The latter
equation has coefficients (1,10,-45,120,-120,210,-45,210)
before division by four. [Exact elimination](ten_jetpair.log)
gives the following necessary identities with Z=q_7:

    q_2 = 3 Z - (61/330) I,     q_5 = -I/66,
    q_6 = 2 Z - I/5.

[Independent check](ten_double_check.log) substitutes both the
constant and homogeneous solutions on all unordered spinor inputs
and every supported output, plus the ordered contraction, and
certifies seven independent columns by reverse pivots. All eight
individual coefficient changes are detected.

Since q_2 factors through U_3 and q_6 through W_3,
rank q_2 + rank q_6 <= m(165) by U_3 W_3=0. Their kernels are
disjoint eigenspaces of Z for **distinct nonzero** eigenvalues
61/990 and 1/10. Their sum has dimension at least 2b-m(165)
and lies inside im Z. This gives m(165)>=b and
rank Z >= 2b-m(165), without assuming diagonalizability.
Similarly q_5 factors through U_4 and Z through W_4, so
m(330)>=b+rank Z. This proves the two inequalities.

In the stated family they require a>=2b, incompatible with
2a=3b except at zero. This proof uses neither a fifth-harmonic
estimate nor a size cutoff nor any assumption of a wave pairing.
