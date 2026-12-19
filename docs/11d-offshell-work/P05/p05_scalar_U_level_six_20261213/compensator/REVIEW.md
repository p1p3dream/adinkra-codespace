# Review supplement: shear descent and a positive control

Read with [FREE-WAVE](FREE-WAVE.md), [the 660 calculation](SHEAR660.md),
[the singlet depth obstruction](SINGLET.md) and [the surviving 120](TOP120.md).
The hand review found no counterexample to the first three arguments.
The fourth is a separate calculation. The archived certificates are
unchanged.

## Why the third-order shear class is defined

The base DVR parameter is **delta=t²**, not t. Use t to display the
two normalized halves. The contracted derivation tJ takes active a
to t r and t r to a multiple of delta a. Consequently it preserves
the integral charge order, by the Leibniz rule on ordered words. It
also preserves the generic kernel of restriction to T: J preserves
T and acts by commutator, with the cyclic scalar invariant. It
therefore preserves the intersection of that kernel with the order
and descends to the **image lattice**, not just to the ambient matrix
space. Equivalently restriction of the commutator is the difference
of the output and input actions on the restricted map.

The candidate has a pure t² representative. Its commutator with tJ
is t³ times a constant map. The distinguished reflection takes J to
-J, so the input contribution to that map is odd under the volume
involution. The output contribution uses one radical letter and
vanishes in the special fibre by radical annihilation. The only
lower odd length is one. Its vector copy is precisely the subtraction
tested by the two-column determinant. Multiplication by delta allows
that subtraction; a length-two map times a single t is not a
base-ring subtraction. Even on the split extension the involution
separates the two parities. The surviving odd class cannot be a
multiple of the even candidate. This rules out invariance of that
line, not merely pointwise triviality of a particular normalization.

## Four-dimensional N=1 chiral control

A free one-singlet quotient exists here. In the complex scalar use
the two barred covariant derivatives as the even chiral projection.
They anticommute with all charges, and the pure-coordinate block
is a unit through p=0. Write e for the projected top scalar word.
In the [control convention](../../p05_117_transverse_restriction_20261212/regular/controls4/gauge.rs)
the chiral basis is e, Q+ e, Q- e, Q+ Q- e. The barred charges
kill e. In the transverse slice p=[[0,u],[v,0]] the two raising
charges are Q+ and barred Q+. On the height-zero basis e, Q+ Q- e
their two rows to the height-one line Q+ e are

    diag(1, -2v).

This follows directly by sliding the barred charge through the two
unbarred ones; the off-diagonal mixed bracket is 2v. Thus the first
cokernel is R/(v) for R=C[u,v], of depth one, consistent with a
free chiral field. The top height is one instead of eight and there
are only two raising labels. There is **no fifth exterior map**, and
the transverse ring has dimension two, not nine: even with a free
source the cokernel depth bound is only one. No negative-twist
contradiction results. The [Rust check](chiral_depth.rs) uses the
actual projection on all 16 columns and four charges; [25 points](chiral_depth.log)
include both null axes and zero. The bracket argument, not the grid,
is the polynomial identity.

Use sh verify-review.sh for integrity checks only. The results are
local worktree notes, not a release.
