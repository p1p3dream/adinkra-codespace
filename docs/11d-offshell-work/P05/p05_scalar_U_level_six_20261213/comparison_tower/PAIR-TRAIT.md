# Visibility, local bases and infinite charge on the null trait

For [STRICT-DECISION](STRICT-DECISION.md), outcome irreducible holds only for the saturated criterion over rational T, and the same note shows the selected module cannot be ordinary supergravity through zero while every ordinary-vertex model is saturated-reducible.

## A. What is excluded

Use [DIRAC-WALL](DIRAC-WALL.md) A, strong generic test over rational T.
For the actual rationally exchanged spectrum of
[PAIRED-ORBIT](PAIRED-ORBIT.md) the two-form must have
**infinite-dimensional image even after reduction at the generic
null prime**, for every possible visible lattice, not just the
incidence construction. The nine longitudinal coefficient operators
are linearly independent modulo finite-rank maps. This excludes
putting all charge on finitely many exceptional modes of the null
fibre. It does **not** exclude an uncharged wave inside that fibre.
The scale of the eigenvalues matters. No physical sign assumption.

## B1. Local basis lemma

Two statements for general strong algebraic towers, not just pairs.

* With K=0, any locally finite equivariant vector-space lift of
  V=L/mL gives an actual free basis of L localized at m (take
  bases in the lifted finite summands). This is an algebraic
  direct sum, not just a formal statement.
* At the DVR R=T_(r), r=p^2, the localized module is free even
  with finite invisible error. Here the proof only needs
  countable generic dimension and separating regular rows.

For the first, every finite subset of the lifts is independent
by a row minor with unit determinant. These lifts span generically:
over the extended generic field consider the map on Res V under
the stabilizer of the momentum. It is injective by the same
minors and is surjective on every little-group type by the upper
bound of DIRAC-WALL B2 and finite multiplicity. Each vector
belongs to the image of a finite Spin span after allowing scalar
extension. Faithful field extension now gives generic spanning
over rational T. Write any section as a **finite** fraction-field
combination; on just those lifts invert the corresponding unit row
minor at m. Thus every coefficient belongs to T_m. This proof
does not apply infinite Nakayama. In particular any proposed
operator has at most finitely many output summands per fixed
finite input space in this basis. Tensor covariance also makes the
matrices row finite on finite types: for a fixed output or input
type the possible partners must share a D constituent after
tensoring with the fixed operator indices, hence occur in a
finite list by admissibility.

For the second, generic countability follows from finite generation
over the central polynomial extension on the generic shell in
DIRAC-WALL B1. The regular rows separate on every finite generic
span by DIRAC-WALL B2, and have values in R since (r) is contained
in m. Exhaust the generic space by increasing finite-dimensional
fraction spaces. Their intersections with L_R inject into finite
free R-modules by finitely many of these rows, hence are finite
free. Each successive quotient is torsion-free by intersection
and finite, so the inclusions split over R. Union of the successive
bases proves the assertion. In particular the null reduction has
infinite dimension. This is a module basis, not a choice of
equivariant splitting for the charges.

## B2. Infinite image, not just a nonzero entry

Assume the transverse skew matrix B=Z/r has the generic spectrum
of PAIRED-ORBIT, with zero on the momentum line. More generally
it suffices that an R-polynomial P in B act on vector indices as
the orthogonal projector p tensor p-flat / r times the field
identity. For the pair take

    P(s) = product_(j=1..5) (1-s^2/j^2).

The identity follows on both geometric components by distinct
eigenvalues, hence over the fraction field; no lattice stability
under B or P is assumed.

Suppose every entry of Z has finite rank modulo r. On the free
R-basis lift those finitely many image vectors and the linear
functionals giving their coefficients (lift each basis value).
Then entrywise Z = r A + F with A integral and F of finite
generic rank. Over the fraction field B=A modulo finite-rank
operators. This is a two-sided ideal even in infinite dimension,
so P(B)=P(A) modulo finite rank. Choose a diagonal entry with
p_i a unit in orthogonal coordinates. Multiplying by r gives an
integral difference

    u I - r P(A)_ii,      u = p_i p^i a unit (no sum),

of finite generic rank. Its reduction has infinite rank, impossible:
the intersection of its finite fraction image with the free lattice
is finite by the row argument in B1. Equivalently every finite
principal minor of this difference is a unit, of arbitrarily
large size.

Write the geometric null momentum as e, choose a dual null vector
and let E9 be the orthogonal screen. Transversality gives

    Z = e wedge a + C,   a in E9, C in exterior^2 E9

with operator coefficients. Modulo finite-rank operators the
coefficient map on the dual has null-little-group stable kernel.
If a nonzero combination of the a coordinates had finite rank,
all nine would by screen rotations. Null translations then force
all C coordinates to have finite rank too: replacing each screen
basis vector by itself plus its pairing with an arbitrary screen
vector times e adds the corresponding contraction of C to a.
This contradicts the previous paragraph. In fact the same holds
if a nonzero a combination is mixed with C, by the two distinct
simple screen types. Scalar extension preserves infinite rank
by the arbitrarily large minor criterion.

## B3. The remaining gap

The scale r is essential for the displayed projector. With the
same normalized B and a charge r^d B, d>1, finite image modulo r
does not give integral B modulo finite rank. Even at d=1 only
the 256-dimensional solution kernel must be uncharged. The
projector argument does not apply to that kernel as a separate
free generic subfamily. Conversely the scaled central variety
does reach the uncharged locus: for a dual null pair e,f take
p=e+u^2 f/2. This is u times the boost of e+f/2 with weights
-1,+1 on e,f. Transport a normalized B with kernel e+f/2 by
the boost; a two-form has weights at worst -1, so u^2 B tends
to zero. A point on the closure is not a field inclusion.
Neither an ordinary wave nor the first normal follows from
[PAIR-BOXES](PAIR-BOXES.md).

## C. Checks

Sol turn 01a27604-8726-7e51-8725-e990cd85d28f supplied the
all-zero obstruction and scaled closure test. The finite-rank
upgrade uses the DVR splitting above. The exact identities in
[ten_pairphase](ten_pairphase.log) check the spectral projector
at all eleven roots. The infinite rank statement is by unit
minors of every order, not extrapolation from finite columns.

Sol hand check 01a2760f-7911-7f93-8ca2-e52d18169f08 confirmed
the lifted basis for K=0 and the finite-rank contradiction.
The finite-K DVR argument and the screen refinement are additional.

## D. Extension to other rationally exchanged spectra

Here is a numerical obstruction independent of the normalization
B, still conditional on **finite** charged image. Write nu(r)=1
at the generic cone. On **every** geometric generic orbit, at
**every** prolongation of that valuation, the coefficient of
degree k in the charges in the ten-space characteristic polynomial
must have valuation at least k. For its constant coefficient
(the determinant, k=10) the bound is **11**. An identically
zero coefficient has infinite valuation. Thus any failure on
even one orbit forces infinite rank and the nine independent
operator classes of B2, even in a rational multi-orbit model.
No semisimplicity of each skew matrix is needed for these bounds.

Here is the proof. For a polynomial of degree k homogeneous in
the entries of Z, with R coefficients, divide by r^k. By B2
the resulting operator x differs from an integral endomorphism
by a finite-rank map. Suppose x acts by a scalar on each of
the finitely many geometric factors, as happens for the
characteristic coefficients (use the eleven-space polynomial
with a factor of the spectral variable removed). Then x is
algebraic over the fraction field and all its scalar values
must be integral over R:

1. Take the span of the image of the finite-rank error and
   all its iterates by x. This is finite over the fraction
   field by algebraicity. Quotient by this subspace. Both x
   and its integral representative preserve it. The quotient
   lattice is free: intersect the subspace with the original
   free lattice, working inside the finite set of basis indices
   supporting a fraction basis for that subspace, and use
   saturation there.
2. The quotient operator is integral. The fraction span of
   iterations of any one vector is finite, and intersecting
   it with the quotient lattice gives a full finite stable
   lattice. Its characteristic polynomial is monic over R.
   Take finitely many such vectors seeing all the eigenvalues
   (the operator is algebraic). No eigenvalue is lost by
   quotienting: each geometric orbit contributes an infinite
   space of sections by positive orbit dimension. Indeed a
   finite closed orbit would be a point, hence Z=0 and no
   nonzero transverse form; this is not the case here. Positive
   dimensional affine orbits have infinite coordinate algebra,
   acting faithfully on the sections.

Finally the vector dual to Z wedge Z wedge Z wedge Z wedge Z / 5!
is parallel to p by transversality. Its scalar multiplier q is
given by dividing one component by a unit p_i, so q/r^5 is also
integral by the preceding argument. This scalar is constant
on each fixed-momentum orbit by covariance. The ten-space
determinant is a fixed nonzero metric factor times r q^2
by the Pfaffian formula in an orthogonal frame. This proves
the extra unit. On the paired example the valuation is exactly
10, not 11. The formula is compatible with the separate projector
proof. Neither this bound nor the projector rules out infinite
charged auxiliaries together with an uncharged kernel.
