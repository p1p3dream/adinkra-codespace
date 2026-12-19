# Height 15: the fourth spinor path

Use [G4-15](G4-15.md) and [SPINOR13](SPINOR13.md) for a
single spinor top and forms only in W1. Write b for the
actual S count at W2. Keep the indexed transpose D=Y^t.

## Scalar extension of 63628

Let W1=(2+a,1,2,3,1), a>=0, and actual W2(Z,W)=(6,6).
The proof for 63628 through the full forward reduced Z
kernel is unchanged: scalar spares do not reach either
Z or W. At S the opposite reduced kernel is therefore
pure scalar by the S-Z edge on G1 and G3. No scalar spare
can have D image in P': subtract R0 and use the injective
length-eleven pullback on Ann L as in [MIX15](MIX15.md).
Indeed all contractions of that exterior reading cannot
vanish unless the reading does. Here P'_S=D R0 by G4-15.
So the dual gain at S is a+2.

The vector's Z part in P vanishes literally by the square
test of G4-15. The vector and scalar spares then yield
at least a+1 S copies forward. The scalars are independent
by exactness at a real unit q, since X(q)W0 lies in L.
If the vector used just those copies, its map at q would
be gamma_v q in each of them up to scale, whereas the
scalar maps give q. Take v the nonzero invariant normal
in V=1+8 for the Spin(7) stabilizer of q. Then gamma_v q
is proportional to q (unique singlet). A scalar adjustment
would put a vector with nonzero spare component in ker X(q),
impossible. P contains no S. The reduced gains add to
3 mixed and 1 pure dual by the same annihilator factorization,
so b>=7+2a. This excludes [63903](ten_wall63903.log).

## No spares at 14

Now W1=(2,0,2,2,1), hence W1=L plus a section of R*.
Suppose b>=5 and actual W3 at G1,G2,G4 is bounded above
by 5,b+3,8 respectively. This includes [64061](ten_wall64061.log).
Put M=X W1. At these three types **X M is exactly three
copies each and is jointly detected by E,Y**:

* Forward lower bounds use the [vector](ten_g1wall.log)
  and [form](ten_formwall.log) readers, determinants of
  absolute values 3136,60,240 respectively.
* In Ann(X M) the dual contributes b at G2 by SPINOR13
  and five at G4 by G4-15. At G1 use the same D^2 L*
  section as in G4-15. With an external vector axis and
  two contracted axes use the (3,2) and (2,3) blade splits.
  [After X^t](ten_mix15_g1.rs) the [two rows](ten_mix15_g1.log)
  on the 3333 head are (-12,12),(-156,-228), independent.
  Thus these two exhaust Ann(X M) at G1 and X^t detects both.

Take real symmetric unit gammas. For ordered blades I of
size j in 0,2,3,4 normalize the section by Y(t)w_I=gamma_I t.
Since X L=P has no S, all S copies in M come from

    f_j(z) = sum_I X(gamma_I^t z) w_I.

The Y read into L has matrix, up to nonzero row factors,

     1 -36 -84 126
   -36 288   0 504
   -84   0 672 504

by the [swap Gram](../minimal_tower/edge641/flip.log) divided
by 32. Directly, the k-row is the signed sum of
gamma_I gamma_K gamma_I over I on a fixed k-blade K,
multiplied by the k-blade count and its transpose sign:
each conjugation gives the sign (-1)^(jk-|I intersect K|),
and a further transpose sign on I converts its inverse.
The first three columns are invertible. Thus M has three or
four S copies. The E read on axis h is the sum of
gamma_I gamma_h gamma_I^t, giving (1,20,-28,14) times
gamma_h, since E kills W1 and [E_h,X(s)]=Y(gamma_h s)
up to common scale.

If there are four copies, f=36 f0+f2+3 f3+2 f4 is killed
by Y and E. So X f is killed by Y and E as well. Inside
X M its G1,G2,G4 components are literally zero. Apply the
longitudinal derivative identity (H X + X H)(q) f = f at a
unit q and project the result onto f0 along the other three
paths and any complementary S directions. H X uses only
grades 0 and 3. X H uses only grade 0 **after this projection**:
L contributes no S, and the images on the other section
grades are precisely the other paths. No identification of
H with Y is needed. By multiplicity one these are the two
diagonal profiles (1,0,0),(0,4,7) of
[THREE-KERNELS](../compensator/THREE-KERNELS.md), which cannot
produce (36,36,36).

If there are three, Ann M contains at least two S copies.
Its intersection with D W1* has just one: P'_S, since the
other three paths from a section of L* are X^t-detected by
the transpose of the rank-three swap. Choose y:S -> Ann M
outside D W1*. Then D y at G1 is zero: it annihilates X M
by anticommutation and is killed by X^t. Apply E*_h to the
zero map on a fixed G1 input. The commutator is X^t-type,
so D(E*_h y) on this input vanishes. But E*_h y is c gamma_h
into the top dual; taking the same vector axis reads R0
via gamma_h squared. Thus c=0.

As in [SEVEN-D1](SEVEN-D1.md), y reads only on ten letters
at the two height-three heads. Use only the simple raises
and D1 rows of the [slot reader](ten_s10one.rs), not its
later pure test. The [nullities](ten_s10one.log) are at most
one per head (5 to 1 and 2 to 1). Both are exhausted in
characteristic zero by Alt11 S inside Alt10 S times S:
by [Hodge and the level-five character](ten_profile63594.log)
3111 and 3333 each occur once, and the contraction embedding
is injective by wedging back. Double contraction is skew,
so all symmetric grades 0,1,4 vanish in these readings.
This is literal vanishing on D y: X^t kills it and all its
word readings are obtained by the first deletion on y.
Project the transposed square to y along D W1*. Its term
with outer D factors through D W1* and disappears. Grades
2 and 3 alone cannot return the identity by THREE-KERNELS.

The [packed test](ten_p15path.rs) uses the actual counts
raw12 plus 4,2,3 respectively. [82 nodes](ten_p15path.log)
leave 64315 as the next relaxed price.
