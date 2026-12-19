# Strict operators: the first possible order and an unrestricted test

Assume the premises of [MOVING](MOVING.md). On the regular theta
module let c_i denote the odd contraction-minus-wedge operators
anticommuting with all 32 charges; use the usual parity shifts.
Order here means the number of c's in the antisymmetrized Clifford
basis, **not** the momentum degree of the coefficients.

## Every strict map of order at most one

Take an even strict covariant map out of N to a finite sum of
unconstrained superfields, i.e. regular theta modules with coefficient
representations. On its cubic cover its matrix of order at most one is

    U(p) + sum A_i(p) c_i.

The opposite algebra description holds over the momentum ring itself:
ordered charge words on the top theta form are a basis by triangularity
in exterior degree, with unit leading coefficients. A graded commuting
operator is determined by the image of that generator. Ordered c words
give all such images by the same argument. This also proves coefficient
independence in the antisymmetrized basis, without dividing by p.
Use separate parity blocks for the two terms.

Write m_j for multiplication by lambda_j from degree two to three.
Killing D_2 forces

    U m_j = 0,                 A_i m_j = A_j m_i

by the one- and two-letter parts respectively. Thus U vanishes by
generation. The multilinear rule on four linear letters

    (i,j,k,l) -> A_i(lambda_j lambda_k lambda_l)

is symmetric: exchange the first two by the displayed identity; the
other permutations hold inside the cubic. It kills every multiple of
a defining quadratic by putting that quadratic in the cubic. Since the
ring is defined by quadrics, the rule descends to a unique coefficient
map P on Gamma_4. Thus the whole map is P D_3. Its scalar PBW equation
is automatic by D_3 D_2=0. This proves necessity and sufficiency, and
covariance descends by uniqueness. Arbitrarily many output copies and
arbitrary regular momentum dependence were allowed.

Consequently **no nonzero strict operator of this order into regular
theta targets has free image at zero**. In particular a free discarded
quotient cannot have a faithful realization of this kind. This includes
a simultaneous family of first-order outputs. It does not follow that
a family containing higher-order outputs has nonfree image.

## An arbitrary-order necessary condition

Let q:N -> C be a strict covariant surjection with C momentum-free,
killing the actual nonzero-null wave as in [MIXED](MIXED.md). In that
note write k:C* -> R(-p) for its unique lift, and M=ker q. At zero let
L be the image of k in the charge head R0/J R0 = Gamma_4 dual.
This is well-defined by taking theta-index zero in the dual cover:
d_4 transpose raises that index. By multiplicity one L is a subset
of the three coefficient types, possibly empty.

**L cannot contain both 28314 and 17160**, even if there are additional
higher charge words and no homogeneous grading on the maps. Indeed
d_3 M0 is annihilated by k(C*) on the vertex by the actual cross
pairing. It is closed under all theta contractions by strictness.
For any of its elements of maximum theta index j apply all j-fold
contractions. Each resulting constant coefficient is annihilated by
L. Thus its leading exterior component lies in 1144 tensor exterior
theta when those two types are present. The leading component is
still killed by d_4, since d_4 lowers exterior degree by exactly one
at zero. The argument applies to each associated graded component
of the induced degree filtration; it does not put the unfiltered
element in the 1144. The plane bound and Spin(10) contradiction of
MOVING section 1 use only the constituent bound on M0, so they apply
unchanged.

The cases not decided this way are the empty head, each single type,
and 1144 together with one of the other two. An empty head does not
imply zero lift: a submodule may be contained in the radical.
