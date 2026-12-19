# A third-layer deficit for both remaining 104 lists

Continue [SEVEN-TWO-PRICES](SEVEN-TWO-PRICES.md) for strict, local,
equivariant free deletions in characteristic zero. Remove the two
104,77,45,44,28,27 lists ending 8 and 18. Twelve seven-package
supports remain unexcluded. No claim about arbitrary gauge complexes.

Write Wj for the layer at doubled first height 16-j. Use X for the
lowering spinor and Y for the raising spinor. On the indexed dual the
lowering spinor is the transpose of Y. At zero momentum all letters
anticommute. S is the transverse 16 and V2 is 3311 (432).

## Counts and first spare

By [D1](SEVEN-D1.md), W0 is a single scalar, c=x77=1+s with s=0,1,
W1=(2+s)S and x44=c+a for a=x45. The corrected reduced G0,G2
formula in SEVEN-TWO-PRICES is used. W2 has 1+c+a copies of G3.
W3 has **1+2c+x44=a+4+3s** copies of V2: the only possible additional
parent is the height-15 spinor and 9 times 16 is 16+128. The
height-16 scalar adds only the vector at height 14. See the complete
columns in [the checker](ten_third104.rs).

Use L=X(S)W0 and R=Y^t(S)W0*, one S each. Put

    P=X(S)L,          P'=Y^t(S)R,
    E=X(S)Ann(R),     E'=Y^t(S)Ann(L),
    M=X(S)W1,         N=Y^t(S)W1*.

P,P' are each G2+G3 by the scalar two-letter test of
[DESCENT](../compensator/DESCENT.md). For s=1 the reduced first
spare has 023 forward and 0234 dual by [SEVEN-SHORT](SEVEN-SHORT.md):
G1 absent, both 0,2 full by transfer, dual 4 full by the head,
forward 4 absent, both 3 full. Thus E/P and E'/P' have exactly
those profiles once for s=1, zero otherwise.

M pairs with N with radicals E,E'. Indeed their remaining sections
are S tensor R* and S tensor L*, paired by a full swap via YX=-XY:
the joint Y on W1 modulo Ann(R) is an isomorphism to S* tensor W0,
and X identifies S tensor W0 with L. Consequently
Ann(N)/E and Ann(M)/E' pair perfectly and have at G3

    (1+c+a) - 1 mixed - 2(1+s) pure and first spare = a-1-s.

This subtracts one mixed space, not two.

## The third-layer sum really is additive

Let A=X(S)Ann(N) and B=Y^t(S)Ann(M) in W3 and its indexed dual.
The entire X(S)W2 annihilates B: YX lands in M. Likewise Y kills A,
since Y kills Ann(N). The composite with label indices retained

    S tensor W2 -> Ann(B)/A -> S* tensor W2

therefore bounds the dimension of this quotient from below. In each
isotype the capacity is at least rank(composite) + dim A + dim B
on multiplicities. In particular no missing perfect pairing on a
chosen mixed subspace is being assumed.

* In the composite, use columns from S tensor M. Joint Y on M
  fills S* tensor L by the full swap. Hence -XY hits S* tensor P,
  of V2 multiplicity two. Dually rows from S tensor N have rank
  two, supported on columns outside S tensor Ann(P'). These give
  two disjoint borders: M is in Ann(P') and N in Ann(P).
* On columns in Ann(P') and rows in Ann(P), Y on the inputs takes
  values in Ann(R); X^t on the rows takes values in Ann(L).
  Thus -XY pairs through the first spare quotients. The two maps
  to label tensors of the spare are the transposes of the reduced
  maps with profiles 0234 and 023. At V2 the paths in the three
  spinors are precisely through 2,3,4, once each by the spinor
  rule. The source contains all three, swap is invertible, and
  the output retains two. This gives 2s more. Ordering the border
  columns first, interior next and complementary columns last,
  with their pivot rows in corresponding order, gives a block
  triangular minor. Thus the mixed lower bound is 4+2s.
* Inside A,B first count X(S)E and Y^t(S)E'. Both include the
  original third images, each requiring V2 as shown below.
  The dual enlarged image needs two further V2 if s=1.
* Count gains from Ann(N)/E and Ann(M)/E' **modulo these enlarged
  images**. A kernel lifts to literal zero by subtracting a tensor
  on E or E'. Pair lifted kernels by the transverse derivative of
  the mixed bracket, as in [SPIN-SWAP](SPIN-SWAP.md). In YX the two
  kernel conditions kill the two terms. In XY the initial Y kills
  Ann(N), and the derivative term after X lands in M annihilated
  by the other input. The remaining gamma pairing descends unchanged.
  Restrict just to G3 on both sides: the V2 loop is nonzero by
  [PF-LOOP](PF-LOOP.md), so these rank gains sum to at least a-1-s.
  Even if other species can share the images this lower bound holds.

## Three-letter reads

Forward, fix a real unit spinor q. X(q) is exact by the single-label
first derivative on these layers. Its kernel at W2 comes from W1.
Under the Spin(7) fixing q, S=1+7+8 and 9=1+8. Neither W1 nor S
has a 21. But G2 and G3 each have one 21 (Alt2 8=7+21,
Alt3 8=8+48), so X(q) on P carries two 21s. The third image is a
quotient of Alt3 S=3111+3311. The 3111, equal to 9 times S minus S,
has just one 21. Thus 3311 occurs.

Dually the scalar word pullback has length 13 and only head 3111
by D1. Under exterior duality its coefficient is the nonzero 3111
in Alt3 S. Test the third-word 3311 by wedging its lowest vector
with that 3111 highest coefficient. Each uses three slots from a
different half of S (first transverse coordinate respectively -1
and +1, since the total is -3 and +3). The wedge is nonzero.
Equivalently some ten more letters evaluate this third word
nontrivially on the head.

For s=1 the two spinors of Ann(L) inject into the two D1 lines at
length 12. R uses only 3111 by the scalar pullback. The extra line
must read 3333. On that head projection **every** descendant from R
vanishes. The [degree-12 certificate](six-local/end77/DECISION.md)
applies directly to this projection, without a graph or eigenvalue
assumption. Its G1-quotient highest multiplicity at 3333 is one
(11 slots, rank 10); on the two wedge copies of 3311, the ten-letter
witnesses of [graph-12](six-local/end77/graph-12.log) read
(-2,0) at mask 60152 and (0,-4) at mask 60138. They separate all
nonzero combinations. Hence two copies are necessary even modulo
the old dual third image. This concerns B only, before any second
spare gains or mixed rank are added.

The required count is at least

    (4+2s) + (1+1+2s) + (a-1-s) = a+5+3s > a+4+3s.

[Ledger](ten_third104.log): the two a-values are affine coefficient
checks, not claims that those points satisfy positivity. Removing
one cost erases the strict gap. No sweep over multiplicities or
reuse of a rank deficit as a rank lower bound is involved.
