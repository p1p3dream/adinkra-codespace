# What changing the equation target can and cannot buy

For [STRICT-DECISION](STRICT-DECISION.md), outcome irreducible holds only for the saturated criterion over rational T, and the same note shows the selected module cannot be ordinary supergravity through zero while every ordinary-vertex model is saturated-reducible.

## A. Separate three tests

Use the same finite characteristic-zero linear model, regular polynomial
maps, strict closure modulo genuine gauge, and Spin covariance. Write
m for the vertex ideal. An ordinary vertex here includes either the
ordinary gauge jump 88, regardless of target, or the ordinary 583
under free-valued regular component equations. A map into a module
of equations with relations, evaluated **inside its own fibre**, is a
different test. On such a fibre even inclusion into a free module
need not stay injective.

1. If the test is exact ordinary wave and first-normal equation
   comparison at every nonzero null momentum, no other off-cone
   solutions, no point-supported field or equation-cokernel torsion
   at the vertex, and no extra intrinsic zero modes, there is a finite
   construction below. It has **zero** intrinsic field kernel at zero,
   not the ordinary 583.
2. If exact ordinary vertex classes are demanded, there is an
   obstruction for any presentation comparing through the selected
   reflexive pair, and a necessary price for general nonfree targets.
   The price is not a classification at arbitrary gauge jump.
3. If physical acceptability includes a single regular reciprocal
   charge Ward kinetic on the field quotient with exactly the ordinary
   nonzero-null kernel and nonzero first normal, the answer is **no**,
   independent of the target or the vertex. See [the normal proof](AUDIT-KINETIC117.md).
   A cross pairing of distinct modules is not that kinetic.

## B. Construction and obstructions

### Strict nonfree examples with no extra intrinsic vertex solutions

Use M -> S from [ACTUAL117](ACTUAL117.md), write F=DM, C=S/F, and take

    S_j = F + m^j S  inside S,       D_j : M -> S_j,       j >= 1.

No change to the field, gauge or charges is made. Charges are T-linear,
and both summands are invariant. This is a finite covariant equation
object, not an infinite tower: for any chosen j use generators of F
and products of degree-j monomials with generators of S, with their
actual relations. It agrees with S on the puncture, including the
entire normal trait at any nonzero null momentum. The equation object
is torsion-free over T. Its cokernel is exactly m^j C inside C, hence
torsion-free **over the reduced cone** by [the matched argument](SHEETS117.md).
The field is torsion-free over T. Neither claim says the inclusion
of equation objects remains injective after tensoring at zero.

Right exact specialization and the module injection M ≅ F give

    ker (D_j mod m) = (F intersect m^(j+1) S + mF) / mF,

where the intersection is taken before adding mF. Artin-Rees gives
a finite c with F intersect m^n S contained in m^(n-c) F for n>=c:
the graded intersection is a submodule of the finite Rees module of
S over the Noetherian Rees ring of m, hence generated through some
degree c. Thus **every j>=max(1,c)** gives the zero kernel. This is
an existence bound, not a computed minimum j. These targets cannot
be free at the vertex by the visibility theorem. They also cannot
be reflexive: they coincide with S off zero and S/S_j = C/m^j C
is nonzero by Nakayama (C has positive cone rank). Their reflexive
hull is S. Nothing is being added as a skyscraper solution. Instead
one changes the equations by a finite colength at the origin.
This does not give a free component observation of these equations.

The price is substantial: even for this zero intrinsic kernel,
every collection of regular scalar observations of the equations
kills at least 586,663 field directions at zero. Thus the intrinsic
test is not interchangeable with local observation by component
rows. Nor does this construction produce the ordinary constant
metric, three-form or gravitino classes.

### Nonfree target price, not just a free target exclusion

For a finite module A set K(A) to the common kernel in A/mA of
all evaluations of Hom_T(A,T), working locally at zero. For any
regular equation map B:L -> Y there is a functorial inclusion

    B₀ K(L) ⊆ K(Y).

Indeed a scalar row on Y pulls back to one on L. Therefore

    dim K(Y) >= dim K(L) - dim ker B₀.

The [top two slices](INVISIBLE117.md) force K(L) to contain an entire
Spin(11) type of doubled height at least n+7, dimension >=935, for
any positive-rank strict model passing the rational saturated test.
Otherwise the adjacent height forces both parities and the two
polynomial kernels. If the intrinsic kernel has dimension 583 it
cannot receive even one such type. By semisimplicity it follows
that **K(Y) itself contains a type of dimension at least 935**.
The elementary difference estimate alone gives only 352.

For the selected inventory and intrinsic nullity 583 the elementary
bound is 586,080. If the kernel has the **ordinary character**, the
stronger bound is **586,663**. Use the nonnegative column prices in
[CHAR117-REVIEW](CHAR117-REVIEW.md): all of K(L) costs at least
586,663 and the charge of each B5 column is at most its dimension.
The ordinary kernel has just 1, 65, 165, 32 and 320. All five have
zero charge. Indeed every positive charge on a tensorial column
is at least 275 and every positive charge on a spinorial column
at least 4224 (the even cuts and the height-10 cut have no spinorial
support). Each exceeds the relevant ordinary dimensions.
Removing K(L) intersect ker B₀ therefore removes no charge. Its
complement maps injectively to K(Y). This proves the claim even
when L is not the selected lattice but has the selected inventory.
The separate 58,672 bound on the field gauge jump still applies.

Finally the intrinsic selected kernel maps to zero in ordinary H³
by the relation-height gap 8 versus 4 of [ACTUAL117-CHECKS](ACTUAL117-CHECKS.md).
Every D_j factors into S, so this remains true for every j,
independently of Artin-Rees. More generally a regular comparison
on the puncture into the matched pair extends by direct image into
its reflexive terms; equality of the compositions extends since the
targets are torsion-free. A comparison to the ordinary complex via
these maps cannot induce an ordinary vertex isomorphism. This does
not rule out an unrelated nonfree model without that comparison.

## C. Check status

The Artin-Rees argument is symbolic, with no search for c. The
[exact sheet reader](sheet117/check.log) checks the raw differences
935-583 and 586663-583. The independent character reader verifies
the price constraints, including high-type clipping. The stronger
bounds above use the displayed small-type and height arguments, not
extrapolation from an example or measurement of a new fibre. The
[ordinary character](../../p05_117_origin_ordinary_comparator_20261209/README.md)
is Sym²(11) + exterior³(11) + 11 times 32. These are results on
distinct contracts, not a declaration that a singular vertex is
physically satisfactory.
