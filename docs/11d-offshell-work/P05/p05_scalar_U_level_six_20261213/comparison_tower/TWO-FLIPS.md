# The 274560 alone detects the Cartan differential

Under [ORDER2](ORDER2.md) and [CARTAN-MOVING](CARTAN-MOVING.md),
the 274560 second row on its own has the **same kernel** on the
cubic cover as the entire Cartan differential G. Thus its image is
not free at zero. The same holds with any other rows factoring
through G. This strengthens [TANGENT](TANGENT.md); the 302016 is
not required. It does not decide that other row by itself.

## A highest tensor and its coefficient 5

Work over the momentum fraction field. Let w=Gf, a theta-valued
Cartan quartic, with c(x)w(x)=0 at every Cartan spinor point x
by the complex identity. Denote the symmetric polar form by W.
Here c(x) means evaluation of the linear differential at the
spinor point, not a derivative in point space.

Start at the highest spinor x (five filled modes). Write X_i for
short-root lowerings in modes i=1,...,5, with spin matrices exterior
annihilation times parity. Put x_i=X_i x, x_ij=X_i X_j x=-x_ji.
The squares vanish. The corresponding short raises E_i can be
normalized so {E_i,X_j}=delta_ij on spinors. Each x_i and x_ij
(i distinct from j) is tangent to the affine Cartan orbit: for
the latter use half the commutator. Hence x^3 x_i and x^3 x_ij are
in the dual of B_4, spanned by fourth powers on that orbit.

For i=4,j=5 the following tensor in spinor points times B_4 dual
is highest of doubled weight 55533:

    x_ij tensor x^4
    + x_i tensor x^3 x_j - x_j tensor x^3 x_i
    - x tensor x^3 x_ij.                                      (1)

Products here are normalized symmetric tensors. This is nonzero
by its first component. The two-index exterior pattern with the
last two modes missing is highest for the adjacent replacements:
the raise from 5 to 4 produces either zero or an alternating
repetition, the others vanish. E_i x_ij=x_j and E_j x_ij=-x_i;
the four terms cancel under either short raise. This identifies
the unique dual constituent by the multiplicity-one table. Taking
permutations of modes and all rotations gives tests for every pair
in every rotated frame. Momentum stays fixed: it is the vanishing
of a projection of the derivative tensor that allows rotating its
dual tests, not covariance of w at that momentum.

Write c_i=c(x_i), c_ij=c(x_ij), w_j=4 W(x,x,x,x_j), and suppress
the argument on w(x). Differentiating the cycle identity along
x_ij gives c(x) 4 W(x,x,x,x_ij)=-c_ij w. If the 274560 projection
vanishes, evaluate (1) and multiply by four:

    5 c_ij w + c_i w_j - c_j w_i = 0.                        (2)

The 5 is 4+1, not a choice of normalization for c.

## Descending the number of tangent charges

Use just modes 1,...,4 in every rotated frame. The c_i anticommute
with one another and with c_ab, with zero anticommutators: a four-bit
spinor paired with a four- or three-bit spinor has total doubled
weight sum at least 4, too high for a vector. This holds after any
common rotation. Write T_I=c_(i1)...c_(ik) w for ordered I in
these four modes, alternating and zero for repetitions.

Suppose all (k+1)-fold expressions are zero in all frames, starting
at k=4. Differentiate T_(I,i)=0 by moving the frame g to
g exp(t X_j), holding momentum and the polynomial w fixed. Each
letter c_a differentiates to c_ja. Move this derivative to the
front with sign (-1)^(r-1) at position r. With I[r:i] replacing
slot r by i, moving the final c_i back to slot r gives

    (-1)^k c_I c_i w_j
      = c_ij T_I + sum_r c_(j,i_r) T_(I[r:i]).

This also applies when i already occurs in I. Subtract the identity
with i,j exchanged and use (2) multiplied on the left by (-1)^k c_I:

    7 Z_(ij,I) + sum_r ( Z_(j i_r,I[r:i]) - Z_(i i_r,I[r:j]) ) = 0,
    Z_(ij,I) = c_ij T_I.                                    (3)

For k<=3 there are at most six terms besides the diagonal 7.
For k=4, I without repetitions contains both i and j, so only
the two replacements leaving I unchanged can survive. Thus Z=0:
the integer system on alternating indices is strictly diagonally
dominant even before any coincident contributions are combined.
Equivalently take a largest absolute entry over the complex numbers;
the resulting injectivity is preserved over the fraction field.

In particular c_12 and c_34 both kill every T_I. Their anticommutator
is a nonzero linear polynomial in momentum. The spinors are, up to
sign, the three-words 345 and 125; annihilating the common mode 5
on one leaves the complement of the other, paired nontrivially by
the skew volume form. The statement persists for each constant
rotated frame. Consequently every T_I is zero. This completes the
descent through k=0, so w vanishes on the whole Cartan orbit, hence
is zero. Torsion-freeness of the target returns kernel equality to
the momentum germ. The conclusion is about the image, not a regular
inverse differential operator on the target.

[Exact check](two_flips.rs) works in the exterior basis of holes
(X_i creates a hole). It applies the five simple raises on the
unquotiented fourth symmetric power and rejects four mutations.
It builds (3) directly from differentiating the full (k+1)-word
before moving letters and reducing alternating indices. The
[minimum margins](two_flips.log) are 7,5,3,4,5. No numerical
specialization of momentum or physical read is needed.
