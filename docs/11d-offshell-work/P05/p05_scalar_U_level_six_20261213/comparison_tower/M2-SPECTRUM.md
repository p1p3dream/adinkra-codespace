# What a regular transverse two-form means physically

For [STRICT-DECISION](STRICT-DECISION.md), outcome irreducible holds only for the saturated criterion over rational T, and the same note shows the selected module cannot be ordinary supergravity through zero while every ordinary-vertex model is saturated-reducible.

## A. Assumptions

Separate a real positive-energy representation with numerical tensor
charges from an algebraic off-shell module. The latter need not have
a Hilbert norm or even charge eigenvectors. A geometric point of
central support is not by itself a vacuum expectation value, a
source, a brane solution or an asymptotic observable.

## B. Three tests

1. **Charge periods.** In the flat probe convention the two-form is
   proportional to the integral of dX^M wedge dX^N over the spatial
   membrane. See [Hackett-Jones, Page and Smith, (1)-(2)](https://arxiv.org/pdf/hep-th/0306267#page=2)
   and [Townsend, (41)-(42)](https://arxiv.org/pdf/hep-th/9612121#page=24)
   for the two- and five-form channels of the algebra. On a compact
   closed membrane with single-valued flat coordinates this integral
   vanishes by Stokes. A single flat oriented plane gives a simple
   bivector density, rank two, not a regular transverse spectrum.
   Its stabilizer in ten dimensions contains SO(2) times SO(8)
   at the orthogonal level: it too has a full torus, but it is a
   **different** orbit from a generic five-plane spectrum.

   A sum need not be simple. On a spatial ten-torus, take a disjoint
   collection of oriented wrapped membranes on the coordinate
   two-tori (12), (34), (56), (78), (9,10). The integrated charge
   in each block is the winding number times the two periods times
   the common normalization. Equal periods and windings 1 through 5
   give distinct positive block strengths. Thus regular full-rank
   periods are kinematically possible with changed topology and
   charged matter. This is not a claim of a bound state, dynamical
   stability, or eleven-dimensional Lorentz invariance of that
   background. A **fixed** nonzero tensor is not invariant under
   the ordinary Lorentz vacuum group. Taking an orbit of tensors
   instead is compatible with covariance of the equations.

2. **Positivity.** In mostly-plus signature take a massive rest
   frame, a purely transverse two-form with components z_i on the
   five orthogonal planes, and no five-form. Normalize so the
   real supercharge Gram matrix is

       M I + sum z_i A_i,       A_i = Gamma_0 Gamma_(2i-1) Gamma_(2i).

   Overall orientation signs can be absorbed into the z_i.
   The A_i are commuting symmetric involutions, product equal to
   the scalar orientation sign in the 32. Every nonempty proper
   product has zero trace by Clifford conjugation (its monomial
   is neither scalar nor volume). Expanding their joint projectors
   therefore gives all sixteen sign choices of the prescribed
   product, each twice. Positivity requires

       M >= max_{prod s_i = orientation} (-sum s_i z_i).

   For the strengths 1 through 5 this is 15 or 13, depending on
   orientation. Mass equal to the sum of the absolute strengths
   always passes this algebraic inequality. The calculation does
   not establish any classical background. At p=0 even with
   five-forms, all the tensor terms are traceless, so positivity
   would force the entire bracket to vanish.

3. **Ordinary punctured wave.** On the specified 256 wave the
   restriction of the bracket is the ordinary one. Linear independence
   of the 11, 55 and 462 coefficient matrices forces every tensor
   operator to vanish there. Independently, on a finite-dimensional
   unitary wave invariant under the null little group, commuting
   Hermitian tensors have finite joint spectrum. Its points must be
   fixed by the connected little group. Under Spin(9) the null-pair
   splitting of the eleven-vector gives no invariant five-form; the
   only invariant two-form line is e wedge q. A null rotation shifts
   q by an arbitrary transverse vector modulo e, so this line has
   no nonzero fixed vector either.

In the strong algebraic problem with only transverse bivectors,
[TRANSVERSE-TOWER B1](TRANSVERSE-TOWER.md) independently excludes
a fixed nonzero charge norm and even any finite list of such norms:
apply the scalar test to the product of the corresponding linear
factors. It does **not** exclude a spectrum varying with p and
collapsing on the wave. Thus physical nonzero periods need additional
sector data, whereas formal off-shell operators vanishing on the wave
do not by themselves force a non-ordinary vacuum.

## C. Controls

[ten_toruswall.rs](ten_toruswall.rs) enumerates both orientation
classes and checks the bounds in this normalization.
[Log](ten_toruswall.log). This is a charge-algebra check only.
