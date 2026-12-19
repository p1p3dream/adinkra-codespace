# A nonzero invariant bivector is compulsory

Work as in [TEN-GATE](TEN-GATE.md), including its ungraded case. The
ordinary incoming quotient N matters here. This is not an assertion
about every representation of the supersymmetry algebra.

**Theorem.** For any nonzero strict covariant T-free quotient C of N,
the invariant symplectic two-letter word acts nontrivially on its
vertex M. In particular **one of the head types must recur** in M,
and

    rank_T C >= 330 · 65536 = 21,626,880.

This is a bound on free deletions before a wave test, not a construction,
a lower bound on fields retained, or an irreducibility decision.

## 1. The hypothetical vanishing produces extra rotations

Work over the complex numbers. Normalize boosts algebraically by
gamma(v)^2=(v,v), and use a skew invariant spinor form J_spin with
J_spin gamma(v) symmetric. Write the bracket matrix as
{Q_a,Q_b}=2(J_spin gamma(p))_ab. An overall nonzero scalar is absorbed
in the definition of the word. Set

    f(p) = (1/4) sum_ab (J_spin^{-1})_ab Q_a Q_b.

Since [Q_a Q_b,Q_s]=Q_a {Q_b,Q_s}-{Q_a,Q_s} Q_b, this gives

    [f(p),Q_s(p)] = Q_{gamma(p)s}(p).

There is no scalar term in f: it is a linear combination of ordinary
commutators. At p=0 it is a central nilpotent in the charge algebra.
Suppose f(0)=0. Take a regular equivariant frame of C at the origin
(successive finite lifts as in TEN-GATE). Differentiation yields

    [A_v,Q_s(0)] = Q_{gamma(v)s}(0),     A_v = partial_v f(0).

Together with the rotations, the gamma(v) on S generate so(12).
Indeed gamma_i gamma_j/2 (i<j) give the rotations in the first eleven
axes and i gamma_i/2 the rotations into a twelfth axis, by Clifford
anticommutation, with i in the latter formula the imaginary unit.
We use gamma(v), not the half-rotation, as the generator with charge
eigenvalues ±1 at unit v.

## 2. The gauge relations pin the implementing algebra

Take the finite-dimensional Lie algebra of pairs (D,A) in
so(12) plus End_even(M) with [A,Q_s]=Q_{Ds}. It projects onto so(12)
by §1. Choose a Levi algebra containing the given so(11) of simultaneous
rotations, by [Levi-Malcev](https://homepage.univie.ac.at/Dietrich.Burde/papers/burde_70_pages.pdf#page=74).
The radical projects to zero and the Levi algebra is a direct sum of
a distinguished so(12) projecting isomorphically, and a semisimple
algebra h commuting with every charge. Original rotations act as the
usual inclusion into the first factor plus some homomorphism to h.

The charge head Y=M/JM, J the exterior augmentation ideal, is a quotient
of Gamma_3 = 1408 + 4224, once each. Its Levi constituents are products
R tensor T. No nontrivial R can pair with a T on which the original
rotations act nontrivially. Indeed a tensor of two nontrivial B5 types
has to contribute its highest sum. In doubled orthogonal coordinates
the only possible splits are

    33111 = 22000 + 11111,     33333 = 22222 + 11111.

The former product has dimension 55·32=1760, exceeding 1408 and too
small to include 4224, and the latter has dimension 462·32 > 5632.
A product with standard rotations trivial on T therefore has T
one-dimensional by multiplicity one. The [D6 to B5 interlacing rule](https://arxiv.org/abs/2310.00323)
leaves only R of absolute weight 333333, restricting to 4224:
both the first and the last consecutive five coordinates of the
absolute weight must be allowed. In particular 1408 alone cannot extend.

If R is trivial, T restricts to precisely one head type: if it contained
both, separate them by restricting h to the image of the rotation
homomorphism instead. Formally use throughout the smaller semisimple
algebra so(12) plus that image. Then the possibilities for T are
irreducible under the original rotations. Consider its whole T-isotypic
block in M under this commuting factor. Its only head is this T, since
there is no other copy. In depth one of the J filtration its charge map
is either injective on S tensor T or zero, by irreducibility for the
product algebra. The latter would give JM_block=J²M_block and hence
JM_block=0. This is impossible: any nonpure charge has zero homology
on M by differentiating the square, and preserves this direct summand.

Injectivity is also impossible. On the top theta form the incoming
D_2 at p=0 gives the relation

    sum_i Q_i tensor m_i(b) = 0,     b in Gamma_2,

in the first layer, with m_i multiplication by the corresponding
linear lambda coordinate [conventions](FIRST-ORDER.md). Its projection
to S tensor T is nonzero for some b because the m_i together span
Gamma_3. Terms from any discarded generator vanish in the first layer,
and other retained heads have different commuting type and cannot
cancel this projection. Thus no trivial-R head occurs.

## 3. The refined spectrum is incompatible with this extension

We have Y=4224 with standard rotations coming entirely from so(12).
The commuting semisimple kernel h acts trivially on Y by the same
multiplicity argument (or Schur after restricting to so(12)). It acts
trivially on M by taking a Levi-stable generating lift of Y. Thus the
original rotations on M agree with the standard ones in the lifted
so(12). Write B_v for the corresponding lift of gamma(v).

The entire kernel of the projection of the pair algebra acts by scalars
on Y. Only a solvable image remains there, normalized by the rotations.
Indeed Lie's theorem gives a common eigenvector; the connected rotations
permute a finite set of diagonal characters of that solvable algebra,
so fix each, and the common eigenspace is rotation stable, hence all Y.
Consequently A_v-B_v acts by zero on Y: a scalar linear functional on
the vector representation would have to be invariant. This difference
commutes with all charges and raises the J filtration. Both operators
preserve it. Hence A_v and B_v have identical spectra refined by the
Spin(10) fixing unit v, including multiplicities.

On the ray p=t v the operator f(tv)/t specializes to A_v. Generically
it has the same commutator on the charges as the exterior number
operator: the +1 and -1 charge spaces are two dual half-spinors of
Spin(10), creating and annihilating in the Clifford simple F. The word
acts within F and has trace zero there. Thus its eigenvalue on exterior
degree j is j-8. This spectrum times the multiplicity character X
specializes unchanged by characteristic polynomials on the Spin(10)
types. In particular the full D6 character of M would equal

    F_centered · X,    F_centered = sum_j ch(exterior^j 16) t6^(j-8)

in doubled sixth-coordinate units. The half-spin weights on the charges
have sixth coordinate ±1 in these units. The centered factor is D6 Weyl
invariant on its own: it is the product of (exp(mu/2)+exp(-mu/2))
over one weight from each opposite pair in the D6 half-spinor. Choose
the sixteen with positive sixth coordinate to see the formula.
[Both chiralities checked](spin12_gate.rs) on the [full characters](spin12_gate.log).

Cancellation in the Laurent domain forces X to be D6 Weyl invariant too.
It does not involve the sixth coordinate, so coordinate permutations force
it to be constant. This is impossible: even a single unrefined F has
inverse B5 coefficient -1 at 42000, by the [price row](ten_more.log)
and [independent interlacing inversion](ten_more_audit.rs). A positive
multiple cannot be the restriction of an actual M. This proves f(0) != 0.

Finally f(0) takes some generator into J²M since it commutes with the
charges. This forces another copy of that generator type in M besides
its head copy. The [inventory](ten_more_audit.log) through D=330 together
with the vector test of TEN-GATE leaves only D=330, twice the restricted
three-form. That case is necessary at equality, not an example.
