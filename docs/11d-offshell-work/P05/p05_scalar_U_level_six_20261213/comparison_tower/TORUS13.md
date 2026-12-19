# The height-13 spinor plus vector-spinor case, without capacity assumptions

Use [TORUS12](TORUS12.md) in the same strict free-deletion problem.
At m=13 a top consisting only of S and Z is impossible with any
multiplicities, even with unrestricted lower packages. Pure S
was already removed by [SEVEN-HEADLINES](SEVEN-HEADLINES.md).
Suppose Z occurs.

## The high hooks cannot be used

As before L is the image of lowering X on the top, L2 its two-letter
image, not the full W2. The following are zero **weight spaces** of
L2, not just zero highest multiplicities:

    5311, 5111, 3331, and every signed permutation.

Use q=vacuum plus full mask. At the two first-layer weights below,
both possible predecessors and both possible outputs have the
indicated dominant representatives:

    H4  (4,2,-2,-2)    5311,3331
    H3  (4,0,-2,-2)    5111,3331.

S and Z have no such weights. The two-letter result therefore
makes these cycles without boundaries, impossible by the unit-label
homotopy. Thus H3,H4 are absent from L, regardless of their capacity
in W1 or their use by the indexed dual.

Apply [EIGHT-SUPPORT](EIGHT-SUPPORT.md) on every Z line: at coordinate
-3 the seven-derivative injection into -4 now needs both H1 and H2
(the eight source dimensions have only 1+7 slots). The mixed G3
system removes G3, and the exact pure-S witness and mixed upper
bound in [FREE-16224](FREE-16224.md) remove every Z component of
the forward G4. The short-Z proof in [SEVEN-SHORT](SEVEN-SHORT.md)
finishes. This replaces the tight-hook premise, not the strict
bracket premise.

## Literal weight tests

Top pullback has length ten. Take all columns of both head
weights in Alt^10 S tensor (S + vector tensor S), imposing gamma
trace and the four simple raises. The resulting modular free
counts are 18 and 8 on 5326 and 724 columns. Index 9 denotes
the separate S. To represent Z in the alternating test omit
vector index 8: the gamma trace determines that component since
its gamma is parity. Apply rotations and root actions on the
**full** vector-spinor first, including index 8.

For each eleven-mask collect the raised-slot relation of TORUS12.
A label s with low bit one inserts r=16-s with coefficient equal
to the exterior insertion sign times the complement pairing sign.
Use the simultaneous axis flips on both spinors and the vector.
For the additional short roots use creator or annihilator times
parity on each spinor, plus the commutator on the vector:
8 to i with factor 2, mate of i to 8 with factor -1. The
two-step version keeps independent relations and drops only
weights farther from a required contraction than the remaining
steps can bridge. Test against every alternating pair at the
indicated total weight. Inserting the remaining label at the
other position changes the sign. A subset of translates suffices.

    head   5311   5111   3331
    3111     52    169    174
    3333     24     78     80

All counts are full column ranks. At 65521 the [first sweep](ten_torus13.log)
gives all except 3111 at 3331, where 132/174 was insufficient.
[Two steps](ten_torus13_pair.log) give 174/174. The [control](ten_torus13_control.rs)
at 1009 reverses the columns, pivot inputs, flip and short-root
orders, computes the complement insertion by gamma action, and
[checks all six](ten_torus13_control.log).

For clarity on specialization: each head coefficient is subject
to integral highest and trace equations. At a prime use the full
kernel, even if modular reduction enlarges it. The sparse solve
uses unit free coordinates. A characteristic-zero alternating
solution with these coefficients could be scaled primitive
and reduced; a nonzero coordinate remains in the resulting
modular basis. All relation evaluations are linear in these
coefficients. The full ranks rule this out. No modular nullity
was asserted to be an exact surviving dimension.
