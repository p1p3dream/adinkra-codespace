# The 1408 pencil: down to one isolated line

Use [ORDER2](ORDER2.md), x:y in row1408_0.tsv and row1408_1.tsv
coordinates, and the free-image premise at zero. For an isolated
line, **only 1:63 remains possible** from this test. No existence
claim is made for that parameter.

## Rotation must preserve every kernel vector at the vertex

Use the parity ray and doubled weights (18,4,2,beta,h), with beta
either 2 or 0, h either 2 or 0. On the raw cubic cover and the
1408 target the sum of the first two coordinates is at most 6 on
coefficients and at most 16 on theta. Thus both must be maximal.
Each cubic mask contains both first bits. On the target the top
is the spinor of the remaining Spin(7) by the highest-weight
construction, with its eight sign weights. Only the rows with
positive third coordinate can occur here: theta, filled on the
eight masks with both bits, must have seven of the masks with
first bit only and none with second bit only, or all eight with
first bit only and one with second bit only. Indeed the required
theta weight is (15,1) in these slots. These are single flips of
0xaaaaaaaa, giving degrees 15 or 17 and transverse weights with
entries +/-1. Hence at transverse coordinate 2 both summands
must contribute +1.

Let F_h denote the full unit parity operator on the indicated
weight. Write P for degree 15 projection and L for the last simple
lowering (remove bit 16 from polynomial and theta slots, counting
multiplicities and exterior signs). A necessary condition is

    for every v in ker F_2, some u in ker F_0 has P u = L P v.

Here subscript 0 denotes last weight, NOT zero momentum. This
follows exactly as in [ROTATION4224](ROTATION4224.md): scale
15 and 17 by 1,t, lower at the vertex, lift back, and read orders
0 and 1. Raw symmetric inputs may be used since the image is the
same. Writing D for F_0 on degree 17 and B for F_0 L P, this is
equivalent to

    rank [ F_2  0 ]  =  rank F_2 + rank D.
         [ B    D ]

Indeed projection of the stacked kernel onto the first input has
kernel ker D and image contained in ker F_2. The equality says
precisely that this projection is onto ker F_2.

## Exact checks

[Signed reader](rotate1408.rs), [log](rotate1408.log): at beta=2
there are 30 columns for v and 20 for the correction. F_2 has two
rows; D has four but rank at most three, since all 4845 four-column
minors are zero as polynomials. The six-row determinant on zero-based
columns 0,1,2,3,30,31 of the stack equals

    94810963968 x^2 (63x-y)^3 (301x-3y).

This excludes all but three points over the algebraic closure.
At beta=0 there are 40 plus 28 columns. The ranks (first block,
correction, stack) at 3:301 are (3,6,10), another violation. At
1:63 the counts (2,4,6) agree, which is not a proof of freeness.

Finally 0:1 is pure 1144. This intermediate occurs once in the
sense that spinor times 1144 contains one 1408 and the quintic
ambiguity contains none. The coordinate (0;3,31,31,31) has
quartic weight (4,4,2,2,2) in doubled units, impossible in 1144
whose maximum doubled sum is eight. Only row 0 reads that anchor.
Thus the nonzero pure 1144 line must have x=0 and it fails by
[the first derivative argument](ORDER2.md).

As elsewhere, an isolated-line verdict does not exclude the combined
two-dimensional span. Build with edition 2021, -O and overflow
checks on.
