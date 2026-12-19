# A two-species spare count on the height-15 spinor

Continue [SEVEN-HEADLINES](SEVEN-HEADLINES.md). Remove seven
more supports and leave **28**. No graded lift, gauge diagnostic
or physical probe is used in the exclusions.

For all nine remaining lists with first label 77, the top is
pure spinor with multiplicity t. The indexed dual maps to G2 and
G3 have full multiplicity by SPIN-HOLES and the D3 test (index
8, ranks 162/162 and 11/11 in ten_levi_lift.log). The first-layer
capacities satisfy u2+u3=2t+x44; the 46 column contributes
+1 and -1. Without 44, zero product forces both forward maps
to vanish. This contradicts THREE-KERNELS. This removes **only**
77,46,43,30,29,10,9 by that argument.

On the six lines marked spare in [the ledger](ten_levi_spare.log)
the preceding head bound gives u1=0 and the full first images
L=023 and R=0234 on t copies, with all other channels absent.
Indeed u1=0 follows from the two capacity sums, not a G1 loop.
Here x44=t+x45+x43 and

    u0=2t+x42, u2=2t+x43, u3=t+x45, u4=t.
    W(3311)=2t+x44=3t+x45+x43.

The last equality counts the whole second layer at 13:
[the column test](ten_levi_spare.rs) counts highest weights, and
the one-step rotation descendants of the top add only 1111 and
3111. There is no other parent reaching height 13.

Use the [two-letter first jet](six-local/jet77/REVIEW.md)
and [the degree-12 test](six-local/end77/DECISION.md). The
first-jet composites there evaluate on the normalized first
images and project back to them. Extra ambient copies do not
restrict the skew parameters: projection onto a chosen image
is made after the unprojected top return. Thus the same lower
bounds apply on the indicated summands. At T2=3311 they give
forward rank at least t and dual rank at least t+r, r>=0.
The mixed swap has rank 2t.

The paired spare spaces Ann(R)/L and Ann(L)/R now have
x42 G0, x43 G2 and e=x45-t G3. Only G2,G3 can reach T2 and
each reaches it once. Use the whole reduced T2 multiplicity
map for both spares together, modulo the respective pure
two-letter images. A reduced kernel vector lifts to a literal
zero by subtracting an element from S tensor L or S tensor R
in this isotype. Pair the lifted kernels by the differentiated
mixed bracket as in [SPIN-SWAP](SPIN-SWAP.md). Its remaining
gamma pairing descends to the perfect spare pairing. On T2
multiplicities it is block diagonal with one nonzero scalar
per species, since the fourth coordinate of 3311 is positive
([PF-LOOP](PF-LOOP.md)). Thus the two kernel dimensions sum
to at most e+x43 even for mixtures, and the sum of rank gains
is at least e+x43. Both enlarged images L2,R2 include both
spare species. They annihilate each other, and the mixed swap
factors through Ann(R2)/L2. The additive bound is therefore

    3t+x45+x43 >= 2t + t + (t+r) + e+x43 = 3t+x45+x43+r.

Equality forces the actual dual T2 rank to be t, with exactly
the kernel of the first-jet composite. On an eigenline the
literal relations of end77 follow. Its archived exterior
degree-12 vanishing applies for every eigenvalue. The last
nonzero descendant has height at least 15-11=4, but on each
list the head is a quotient of Gamma_3 with height at most 3.
This is the contradiction. No transfer when the second-layer
capacity changes is presumed.

## Separate sign correction, not an exclusion

The exploratory incoming calculation in ten_levi_incoming.rs
and ten_levi_3.rs used a wrong back-substitution sign. Discard
their apparent injectivity. The exploratory forward/polar/audit
and signed attempts are not certificates. The corrected
[reader](ten_levi_reconcile.rs) and [polynomial check](ten_levi_signed_mod.rs)
agree on masks 6143,7935,8183 with blade masks 145,131,273
and head inputs 0,0. The three gauge rows are

    (0,0,33974), (0,0,33974), (0,0,32356) mod 65521.

These have rank one modulo this prime, not three. In particular
they do not exclude the F023 plane. No rational rank upper
bound is inferred from this.

Here A is the single-minus letter term on words of length 13,
B the all-plus term with one minus in the symmetric head,
written as a polarized cubic with coefficient 3. The raising
equation is cyclic sum B(x,y;gamma_i z) = -gamma_i wedge A(x,y,z).
The augmented columns of the row solve store **minus B**.
Gauge contraction is direct minus B by the symplectic pairing,
so one adds those columns. These are identities on pullbacks
at fixed word length: at the vertex d2=lambda partial_theta
itself has a fixed length shift. No splitting by word length
in the quotient is assumed.

Positive test in coordinate variables: H has all bits except
2,4,8. The mixed monomial on H has two plus coordinates 0 and
minus coordinate 0. For s=0,1,2,4,8 take the minus letter 15
times contraction of H at 15-s, times the two 0 coordinates and
coordinate s, with coefficient minus the complementary spin
pairing sign of s. Add the minus letter 14 times contraction at
0, with third coordinate 14. The latter term has zero raising
contribution and nonzero direct gauge term. In the
[check](ten_levi_signed_mod.log), after solving and lifting this
control, all five nonzero polarization terms cancel exactly and
the two gauge contributions are +1,-1. Dropping the latter
monomial leaves a nonzero gauge reading. The target forward
substitutions are modular. [Wrong-sign mutation](ten_levi_reconcile.log)
reproduces the spurious full minor. The diagnostic is not a
decision on the full incoming arrow.
