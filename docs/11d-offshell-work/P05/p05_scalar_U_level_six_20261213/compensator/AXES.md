# Moving the weight axis leaves eight inventories

This is a necessary condition on the **free saturated kernel** in
[KERNEL](KERNEL.md), not a free quotient, full gauge-complex or physical
irreducibility result. From the [38 after the slice test](SLICE.md),
the new counts remove 9+7+11+3. The only remaining right dimensions are
54392, 54393, 54394, 54513, 54514, 64875, 64876 and 65535.
In particular the generic kernel rank, if it exists under these hypotheses,
is at least 54392 times 65536.

## An equation independent of multiplicity choices

Keep the rest convention of [the first layer](LAYER.md). For right
width r=8-k, consider k=2 or 3. On the Fock creation space V of dimension
16 the doubled first Cartan acts by a symmetric Clifford involution g
with eight signs of each kind. This is the rotation mixing the
distinguished axis with a transverse unit vector, multiplied by a
common imaginary normalization. Indeed the nine mixing matrices on
the chiral 16 are proportional to the nine transverse Clifford matrices;
their commutators give the transverse rotations. The diagonal Spin(9)
acts on V by orthogonal matrices.

In an eigenframe, fill the eight positive slots. Every monomial within
Hamming distance k-1 of this mask has weight strictly greater than r.
It lies in the annihilator T of the retained rows: their weights have
absolute value at most r. For the expression at rest from SLICE, right
cancel the monomial. The resulting row-valued sign polynomial vanishes
on that ball. Take the alternating difference on a set J of k-1 indices,
at the centre. Lower terms disappear. Only the k-sets containing J
survive. Dividing out the common factors and cancelling the Clifford
word c_J on the right gives

    sum_{j outside J} b_{J,j} c(g e_j) = 0.

Here b is alternating in all k indices; commuting the final c_j past
the common word changes only a common sign. Centre signs are the
negatives of the eigenvalues. Invariantly this is contraction of
b in A* tensor exterior^k V against the map v -> c(g v).
This formulation is basis independent. Rotating the eigenframe by
Spin(9) gives all nine equations, not just one. For k=2 the centre
equation after summing the first differences forces b_empty=0.
For k=3, if the triple is zero, first differences immediately kill
every single. No absent eigenvalue or test row is taken as a zero read.

## Modular certificates for characteristic-zero injectivity

The joint kernel is Spin(9)-stable. It is enough to test doubled weights
0000 and 1111. Every integral irreducible contains zero, every spinorial
one contains the minimal spin weight: starting at the dominant highest
weight, subtract short coordinate roots while a coordinate exceeds the
required minimum. Each step starts at a positive coroot pairing.

[Weight calculation](axes_weight.rs) uses a four-bit Pauli model. The
omitted i on the second of each paired gamma string does not affect
the individual equations. Its square sign is restored in the Casimir.
Opposite basis vectors j and 15-j pair with sign (-1)^popcount(j & 10).
The first octet creates, the second contracts with twice that form.
Rows have the negative of the oscillator weights, including the vacuum
shift. For exterior inputs the ordered Clifford word is antisymmetrized:
each matched pair contributes its product minus its metric pairing.
[Results](axes_weight.log) modulo 65521:

* Triples: 1088/1088 and 768/768. [Independent check](triples.rs)
  uses columns via the self-dual Clifford simple, a different polarization,
  reversed strings and actual imaginary unit 256 modulo 65537. The Gram
  weights negate the imaginary axes (the unweighted transpose would
  not be a positive-form check). The [determinants](triples.log) are
  32765 and 50684. This disposes of every remaining width-five case.
* Pairs: 212/212 in the spinorial test. At weight zero, 292/320 before
  any extra input. On adding the missing 1050 in degree four, or just
  the 44+495 part of a completely missing 770, the result is 320/320.
  These are separate tests, not stacked. The transverse projectors are
  those of LAYER. In particular no argument replaces a missing 770
  line by the pure lower 770.
* For a missing 4125 the first partial sample was not sufficient.
  In exterior degree eight the transverse Casimir values 128 and 144
  are exclusive to the 4125. Kill all other eigenvalues, including
  the shared 168. Apply up to three mixing generators to those inputs,
  staying inside that same Spin(10) type. [Boost test](boost8.rs)
  gives [320/320](boost8.log). No quadratic Spin(10) separation at
  middle degree is used.

[Independent orthogonal construction](axes.rs) works modulo 65537
in the signed real nine-gamma frame. It uses the two-letter rotation
square rather than the iterated derivation and no minimal-weight
shortcut. Each pair unknown has a color given by the binary color of
its row index with both oscillator bits toggled. Every equation is
checked to have only one color. Eight colors already have rank 1920
from the nine axes. Each of the remaining eight reaches 1920 separately
with the 1050 or 44+495 rows in [this log](axes.log), and separately with
the 4125 in the [independent boost test](boost8_audit.rs) and
[log](boost8_audit.log). Thus all 30720 unknowns are accounted for
in each applicable case. The exploratory 36 and 84 rows are not used
for any count. A deficient sample is not an existence result.

[Count check](axes_count.rs) binds those ranks to the [eight remaining
vectors](axes_count.log). At width six each remaining inventory retains
one of two 770s. By the reflection argument of LAYER any missing line
effective on 44+495 on the surviving chirality is already impossible.
The other reflection sector is not interchangeable with it. Widths
seven and eight have not been changed here.
