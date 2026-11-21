# Finite graviton-continuation gate for the new scalar constraint

Status: derived finite test, not an executed graviton-lift calculation.
The exact42260-dimensional kernel just obtained is on a minimal Clifford
module. The exterior scalar superfield is the much larger regular-module
realization. Those spaces must not be confused.

## A finite stopping rule on a fixed non-null momentum ray

Write D_a(t)=partial_theta_a+t M_ab theta_b using the convention-bound
symmetric momentum pairing. The new operator is a pure PBW-antisymmetrized
word of16 such D's, with constant invariant coefficients.
A term containing j multiplication pieces has momentum order j and
changes theta degree by-16+2j. Thus it lowers

  combined degree = theta degree - 2*(momentum order)

by exactly16. This remains true after normal ordering and contractions.
Let h be the degree16 graviton datum, and suppose U(t)=h+O(t) is a formal
solution. Project U to combined degree16. Every other combined-degree
sector satisfies a separate equation and cannot repair this sector.
The relevant continuation necessarily has the finite form

  U_h(t)=h+t U_18+t^2 U_20+...+t^8 U_32.

Conversely, a solution of this finite system supplies a formal solution on
this ray. No higher momentum coefficient can belong to combined degree16,
because the exterior algebra stops at theta degree32.

At t=1, each output theta degree in this combined sector has a unique
momentum power. Therefore the ray problem is equivalent to

  Omega(D(1)) (h+U_18+...+U_32)=0,

with all theta degrees below16 forced to vanish and the degree16 component
fixed to h. Equivalently test whether h belongs to the degree16 projection
of ker(Omega(D(1))) intersected with the even exterior filtration F^16.
This is a finite linear lifting problem, not another unbounded grade scan.

## Required implementation bridge

Before applying the minimal-module kernel to this problem, certify the
exterior-to-regular-Clifford comparison against the actual D operators.
The exterior theta generators and Clifford D generators are related using
the inverse momentum pairing; they must not be identified by matching
array indices. Check that comparison on the established quadratic scalar
operator and on explicit single-generator actions. Include the signed
PBW antisymmetrization and the scalar/graviton fixture conventions.

Then exploit the Spin(10) little-group decomposition and exact Cartan
weights to reduce the finite linear system before allocating matrices.
A failure for one graviton datum on one non-null ray excludes this
undressed lift for the pure Omega constraint. A successful ray lift is only
a necessary test for a globally polynomial Lorentz-covariant lift: gluing
across momentum directions and behavior at the origin/null cone remain.

## Scope

The finite bound8 is specific to a pure degree16 homogeneous operator,
a degree16 undressed leading datum, and the stated fixed-ray formal
problem. It is not a completeness bound for all parent constructions,
all scalar operators, or gauge subquotients. A compatible graviton lift
would still not prove irreducibility or off-shell supergravity.
