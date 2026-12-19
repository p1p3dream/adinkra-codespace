# The ten-step endpoint is impossible

Continue [TEN-SPACE](TEN-SPACE.md). Every nonzero graded strict T-free
quotient there must reach **charge length at least eleven**. In
particular it has some socle in theta degree at most 21. This is a
bound on the smallest socle degree, not on the largest one.

## Two special transverse sections

Use the lifts to Spin(11) of sign changes in four and six orthogonal
vector directions. In the spinor S the two eigenspaces S+, S- have
dimension 16 each, with eigenvalues ±1 or ±i respectively. These
facts follow by multiplying the corresponding Clifford generators,
or by the half-spin factorization under the orthogonal splitting.
In both cases the pure cone has codimension at least five in each
eigenspace:

* Four: the summand is the eight-spinor of Spin(7) tensored with
  a half spinor of Spin(4) of dimension two. Write a point as (u,v).
  Its quadrics require the seven vector bilinears
  (gamma(a)u,v) to vanish. For nonisotropic u the seven gamma
  images are independent by the Clifford form. For nonzero isotropic
  u their rank is at least four since the annihilator is totally
  isotropic of dimension at most three. The pair dimensions are
  at most 8+1, 7+4 or 8 (u=0).
* Six: the summand is a half spinor of Spin(6), dimension four,
  tensored with the four of Spin(5). The six bilinears are the
  symplectic pairings of the four rows. Their span must be isotropic,
  contained in a Lagrangian plane. There are three parameters for
  that plane (a symmetric two-by-two graph in a chart) and eight for
  the rows.

For the identifications: the invariant skew form on S pairs the
four-flip summand with itself, by the symmetric Spin(7) form times
the two-dimensional skew form; Clifford multiplication by the seven
preserves the summand. For six flips it pairs opposite summands.
The six gamma matrices interchange the two four-dimensional half
spinors, giving all alternating forms on the first four by
equivariance and dimension (the vector is their exterior square).
The second four carries the skew spin form of Spin(5). The bilinear
is nonzero in each case by invertibility of a nonisotropic gamma
and nondegeneracy of the indicated pairing. Thus these are the
actual vector quadrics, not additional Cartan equations.

For each lift g take W a general five-space in each eigenspace,
summed. There are no fixed pure lines by the codimension bounds.
Away from the eigenspaces, containing a given line costs 11+11=22
conditions in the product of Grassmannians. The incidence over the
smooth orbit there is smooth: choose the two five-spaces through
the two nonzero components independently. Its dimension equals the
base dimension. The smaller orbit is avoided by dimension, and a
projective section cannot be empty. Hence the map is dominant and
generically finite, with reduced transverse general fibre in
characteristic zero (the extension of function fields is separable).
Thus the ten-space calculation applies to these W too, with no
fixed points among the 220 lines.

## Why both traces must vanish

Suppose the longest length is ten. The splitting of TEN-SPACE has
free summands starting only at zero, and line summands starting only
at one. Consequently

    dim M1 = 10 c + 220 m,     dim M = 1024 c + 512·220 m.

The second dimension is a multiple of 65536; each possible c is
divisible by 64. Thus dim M1 - 10 c is a nonnegative multiple of
7040. Moreover the natural map

    direct sum_i H(M,Q_zi)_1  ->  M1 / (W Y)

is an isomorphism: take the class of a cycle, well defined since
boundaries lie in W Y. In the splitting each summand maps to its
own generators modulo W Y. This description is equivariant even
though the splitting need not be. The trace on that quotient is
zero since the lines are permuted without fixed points. And W Y
is isomorphic to W tensor Y with trace zero since tr(g|W)=0.
So **both** traces on M1 vanish.

## Finite contradiction

M1 is a quotient of S tensor Y. For both heads one may subtract
55 and 462 from the upper inventory: these are Gamma_2 and its
linear gauge arrow is injective by multiplication in the domain.
We also check without that subtraction. The following counts are
of multiplicity patterns, not of subspaces. The two single-trace
columns impose that trace only, after the dimension conditions.

    head       dimension passes   four    six    both
    1408               5             0      0      0
    4224               0             0      0      0
    both              41             1      5      0
    both, no gauge   131             5     10      0

[First reader](ten_double.rs) uses the [head inventory](head_ten.log)
and the B5 alternating sine determinant. For r angles at pi use
the even Taylor orders 0 through 2r-2, with column factor
(-1)^((a-1)/2) for odd shifted doubled coordinate a. At the
remaining angles zero use odd orders 1 through 2(5-r)-1.
The common row factors and Vandermondes cancel in the ratio to
the trivial character. [Counts](ten_double.log).

[Second reader](ten_alt.rs) obtains the inventory by all dominant
spinor shifts, and reconstructs the traces independently by
triangular subtraction in products of two vector exterior powers.
All types have at most two columns. The product of columns a,b
has the desired top once, and every other term precedes it when
ordered by total boxes, then shorter column length. Products are
decomposed by the shifted Weyl rule. Signed vector weight sums
give the product traces. The integer recurrence includes a control
retaining even the gauge slots. [Audit](ten_alt.log).

Neither test assumes the generic multiplicity is a physical
spectrum. Longer quotients remain open.
