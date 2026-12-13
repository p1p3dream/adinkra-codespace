# Full quartic polynomial for the pinned 117 pivot

The actual selected equation seed coordinate is
\((\delta\hbox{-order},r,u,m)=(0,0,191,46879)\).
Its doubled compact weight is \((-4,2,2,2)\), checked against
the exact signed Cartans in the [common adapter](../adapter-control-v4.json).
At \(r=0\), a quartic with first compact weight \(-4\) can
only use the eight labels \(24,\ldots,31\). In binary order the
other three doubled target weights specify one occupied letter
in each of the three lower bit positions across the four
chosen factors. The resulting **five** sorted quartic
monomials are exactly those in
[pivot-polynomial.json](pivot-polynomial.json).

The executable independently verifies all 396 polarized
pure-spinor quadrics on this eight-label linear plane,
and that no equation in the 5,742-row common reduction
contains any of the five monomials as a pivot or tail.
Thus the restriction on this plane selects the actual
common-basis coefficients. In this particular weight it
contains the **whole** polynomial, not just selected terms.

## Exact interpolation

Use the six signed negative/positive Spin(7) roots among
the last three \(B_4\) simple roots, in their independently
recorded chronological order. With \(I+N\) on the compact
spin labels, these words act on the same eight-dimensional
plane. The exact output-value transport is computed by
transposing the right-Clifford Fock lift and the increasing
dual radical exterior action. The inverse order of
transpose application, the signed wedge insertion, and the
factor \(1/4\) in the right spin lift are enforced in the
checker. The radical input is allowed to move, but is irrelevant
to this \(r=0\) component. Only preimages of the chosen output
were contracted against authenticated archived values.

Breadth-first stencil selection scanned 76 orbit points
using short words and chose five exact independent rows.
Their determinant is \(-1\), and their maximum chronological
length is four. Three further held-out words give the same
result. The signed quadratic
\[
 J=x_{24}x_{31}-x_{25}x_{30}+x_{26}x_{29}-x_{27}x_{28}
\]
is preserved by all six literal root steps, checked by exact
polarization on the eight-plane. The resulting full pivot
polynomial is
\[
 a\,x_{24}^2 J,\qquad
 a=\frac{560236344469793728921169155178287625428992}
         {458961804539403569549767}.
\]
In particular the coefficient at packed key 812892,
\(x_{24}x_{25}x_{26}x_{28}\), is exactly zero. The other
packed keys are 811807, 811838, 811869, 811900 with signs
\(+, -, +, -\). These are literal rational coefficients,
not modular reconstructions or guessed normalizations.

The compact covariance is the inherited scalar-seed covariance,
not independently asserted for arbitrary noncompact descendants.
The stored inputs are the SQPGATE1 gamma binary, exact common
reduction TSV and archived compact equation seed, all addressed
by SHA in the checker. No physical read or threshold replay was
performed. No other full output coordinate was reconstructed.
