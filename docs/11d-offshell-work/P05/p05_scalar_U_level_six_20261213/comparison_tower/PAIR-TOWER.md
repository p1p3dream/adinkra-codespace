# Central tensors and infinitely many polynomial auxiliaries

For [STRICT-DECISION](STRICT-DECISION.md), outcome irreducible holds only for the saturated criterion over rational T, and the same note shows the selected module cannot be ordinary supergravity through zero while every ordinary-vertex model is saturated-reducible.

## A. Which test?

Change **both** field/equation finiteness and the translation-only
bracket in [STRICT-VISIBLE](STRICT-VISIBLE.md). Work over rational
T with the rational null and spin conventions of [EXACT120](EXACT120.md).
Use algebraic, locally finite Spin covariance, commuting tensorial
charges and strict closure before equations. Use the direct K=0
version, not the requirement H=583. Allow infinitely generated
equation targets too. The fields below are already after gauge;
one can use a free cover and its actual kernel as gauge.

Both examples have countably infinite T-rank, ordinary punctured
null kernel and first normal, no other punctured solutions,
torsion-free fields and local equivariant indecomposability.
But the two possible extensions of the rank test differ:

* Smaller cardinal rank: no nonzero finite-rank invariant subfamily.
  The universal example in B2 passes, with a free, nonempty vertex.
  It has proper saturated submodules of the **same** infinite rank.
* No nonzero proper invariant generic subspace at all: the incidence
  example in B3 passes even this test, but has **empty field fibre
  at zero**, so direct visibility there is vacuous. It is not
  separated for the momentum-adic filtration.

Neither example provides ordinary supergravity through zero.
The central coordinates are internal operators, not new spacetime
momenta. In both examples the actual tensor charges vanish on
the physical wave. The finite-spectrum step of JACOBI32 fails:
commuting operators on an infinite space need not have joint
eigenvectors.

## B1. Making an equation kernel rather than a subquotient

Write r=p² and let B denote the torsion-free field module.
In each case we embed the ordinary wave bundle W on the punctured
cone as a family of 256-dimensional subspaces of B/rB, stable
under all operators. Use ordinary wave parity 44+84 even, 128 odd,
trivial radical and null rotations. Take N in B/rB by intersecting
with this space at the generic cone point. The constructions below
explain why N on the puncture is the indicated locally split
inclusion as a module over the cone, including after taking fibres.
Let Ñ be its preimage in B. Set

    D: B -> Y = r^(-1) Ñ  inside B[1/r],   D(b)=b.

Equivalently take Y=Ñ and D(b)=r b. No momentum inverse is
required in this description. Stability makes this a strict
intertwiner. It is an isomorphism off the cone; coker D=N.
In the first description rY=Ñ. The kernel after reduction modulo
r is Ñ/rB=N. At a nonzero cone point lift a local basis n_i of
N to b_i in B. In the first description Y is presented by B
and 256 generators y_i with r y_i=b_i. These are all relations
beyond those of B: reduce a putative relation after multiplying
by r, use independence modulo r, then cancel r. On the fibre the
b_i remain independent, so the kernel is exactly their span and
the cokernel has basis y_i. The derivative in the r direction
sends b_i to y_i modulo the old image. This proves the normal
claim without assuming base change for a generic kernel.

## B2. Universal polynomial tower: a nonempty visible field fibre

Let y run over independent two- and five-form variables. Let B be
the left regular Clifford order over T[y] with symmetric bracket
the ordinary vector p plus tensor channels r y. The even tensor
operators multiply by r y and commute with every charge. PBW
gives a free T[y] basis of size 2^32. In particular B is T-free,
its regular coefficient projections separate B₀ and it is
m-adically separated, m=(p). On B modulo m the algebra is exterior
over the connected polynomial ring in y.

An invariant generic subspace is stable under all y by extracting
the two tensor channels and dividing by r. Every nonzero vector
has infinitely many independent multiples by powers of one y.
Conversely the ideal of all y is proper and saturated (its quotient
is T-free). A charge-commuting idempotent over the local ring at
zero commutes with y by cancelling r. Thus it is right multiplication,
and modulo m is 0 or 1 by the nilpotent exterior ideal. Apply
idempotence and m-adic separation to it or its complement. There
is no proper local charge summand.

At a nonzero null e the product of all sixteen radical letters
times the active regular module is a subspace isomorphic to
End(F)=F tensor F*, where F is the ordinary active 256. This follows
by PBW and the split active matrix algebra; the radical volume
line has trivial stabilizer action and even parity. Null rotations
change an active lift by radical terms killed by the volume.
For the residual F* use the even 84. The linear polynomials in y
contain null-rotation invariant vector and four-form slots for
Spin(9): as tensors these are e wedge transverse one- and
four-forms, using the invariant metric to identify duals.
Their products contain the 84 by contraction
9 tensor exterior^4(9) -> exterior^3(9), surjective on basis blades.
The two variable sets are independent. Pair this copy with the
84 in F* to make an invariant. The remaining left F is W.
Transport under Spin over the null orbit. This inclusion uses
only a finite polynomial degree in y and splits locally there by
a nonzero minor. The generic intersection of B1 gives the same
bundle since its quotient on the puncture has no cone torsion.
This is not an identification of the solution kernel at zero.

## B3. A single generic central orbit with actual wave

Use the incidence ring

    R = T[q]/(q², 2(p,q)-1),    e=p-rq.
    e²=q²=0,    2(e,q)=1,    p=e+r q.

Equivalently this is the affine normalized null-pair variety times
an independent affine r-line. It is geometrically integral, and
dominates momentum space, so T embeds. Spin acts transitively on
normalized pairs with stabilizer Spin(9). The projection to nonzero
p is smooth (the two q-gradients are independent). At generic p
the q's form one geometric Spin(10)/Spin(9) orbit, an affine quadric
of dimension nine. Use **only** the two-form extension with

    Z = r p wedge q,   i_p Z = r² q - (r/2) p.

The nonzero scalar convention for the two-blade map is immaterial.
All q coordinates are recovered by the bracket at generic p.

### A polynomial family on the incidence space

Over the normalized pair split the labels into the radical of the
form at q, then that at e. These are complementary rational 16s.
The vector bracket has diagonal blocks b_e and r b_q with b_e,
b_q nonsingular on the respective slots. The two-form e wedge q
has only a mixed block C by the opposite boost weights. Thus the
bracket form, with a common factor of two suppressed, is

    [ b_e     r C  ]
    [ r C^t   r b_q].

Orthogonalize the second slot by subtracting r b_e^(-1) C times
the first. The new second form is r(1-c r)b_q since C^t b_e^(-1) C
is a scalar multiple c b_q by Spin(9). These are constant rational
intertwiners at a fixed rational pair. The change is triangular
with polynomial inverse. Use the two ordinary rational graded
active modules F_e, F_q of EXACT120. In the second multiply the
**even-to-odd** block by r(1-c r), leaving odd-to-even unchanged.
This scales the anticommutator as required and kills the entire
even 44 at r=0. The reverse choice would not do so.

Take F_e tensor F_q tensor 44, with first parity on the second
operators, then undo the triangular change of labels. Transport
this stabilizer representation and its operators by Spin, forming
the associated vector bundle on the normalized pairs times r.
The construction is rational by descent along the frame torsor;
it does not choose a global moving frame. Its global sections B
are projective of rank 2,883,584 over R, torsion-free of countably
infinite rank over T. The second form need only be nondegenerate
**generically**; D is an isomorphism wherever r is a unit regardless
of any other degeneration of the bracket.

### Why the generic action has no proper joint subspace

A joint invariant subspace over Frac(T) is stable under the whole
incidence coordinate algebra there by the displayed contraction
formula. This makes it a finite submodule over that Noetherian
algebra. After geometric base change the stabilizer Spin(10)
acts transitively on its spectrum. The submodule and its quotient
are bundles by generic freeness and transport. At a pair, the first
two factors give a simple for all 32 letters and their matrix
algebra is full. The remaining 44 is a single simple Spin(9)
type. Thus the fibre is either zero or everything. This proves
the stronger generic claim, hence also local equivariant
indecomposability by torsion-freeness. The same generic argument
applies to rational equivariant local idempotents.

### Descent of the wave

On r=0 pull the ordinary wave bundle back from p=e to the pairs.
At a pair its injection uses the identity on F_e and the invariant
metric tensor in 44 inside F_q paired with the final 44. This
intertwines all charges by the parity choice above. Equivariance
on the incidence orbit gives a map of the **pullback**; taking
sections pulled back from e, not all q-dependent multiples, retains
exactly the ordinary null-translation action.

Over a punctured cone chart choose a null complement q₀ by scaling
a fixed null vector with nonzero pairing. All other complements
are q₀+v-v² e with v transverse to the pair. Thus the incidence
projection has local sections and affine-nine fibres there. Evaluation
at q₀ followed by a local retraction of the bundle inclusion splits
the inclusion of wave sections over the base chart. To check generic
intersection, evaluate a putative generic wave section there to
recover regular base coefficients. Its difference from the pullback
vanishes generically, hence on the chart by torsion-freeness over
the cone. This works on localization because the projection is affine
and B/rB is the section module of the restricted bundle. B1 now
gives an ordinary kernel and first normal at **every** punctured
null momentum, not just a quotient in a filtration.

Finally 2(p,q)=1 gives mB=B. The field vertex vanishes and every
regular scalar row at zero is zero by Krull intersection. No
field section is supported at zero, but the m-adic completion is
zero too. K=0 here tests nothing. This example fails any requirement
of a nonempty field vertex, a separated momentum filtration or
ordinary zero classes. No assertion about the target vertex follows.

## B4. Direct visibility forces an empty vertex on this generic orbit

Take **any** algebraic locally finite Spin lattice L with the same
generic equivariant charge module as B3, and regular component rows
as in STRICT-VISIBLE. First L₀/K is finite-dimensional. Indeed the
generic geometric Spin(10) module is the sections of the homogeneous
bundle with finite Spin(9) fibre E. The multiplicity of a Spin(10)
type M is dim Hom_Spin(9)(M,E), by evaluation at the basepoint and
equivariant transport. It is finite. D5 to B4 interlacing bounds
the second orthogonal coordinate of every occurring M by the
maximum first coordinate of E.

Any finite Spin(11) subspace of L₀/K lifts equivariantly into L
by local finiteness and reductivity. Separating regular rows on
it have a minor which is a unit at zero, so its restriction to
Spin(10) embeds generically. For any B5 weight a in this subspace,
the D5 type

    (a₂,a₃,a₄,a₅,a₅)

occurs by interlacing (the repeated final coordinate handles
half-integral parity). To bound **a₂**, also use the occurring
type (a₁,a₂,a₃,a₄,a₅). Thus only finitely many tails occur,
and each contributes finitely many copies by the common D5
type above. This proves the assertion without assuming L finite.

If dim K is finite, n=dim L₀ is now finite. Lift a basis of L₀.
Iterating L=N+mL for their T-span N gives L=N+m^k L for every
k. All (n+1)-minors of any stack of local row values therefore
vanish modulo every m^k and hence in T_m. This uses separation
of the coefficient ring, not L. If any local row were nonzero,
the common annihilator of all rows on sections would be proper
and invariant. Generic joint simplicity would make that
annihilator zero. Rows separating sections also separate every
finite independent tuple over the fraction field, by clearing
denominators. A tuple of size n+1 exists by infinite generic rank,
contradicting the minors. Thus all rows are zero, K=L₀. In
particular direct visibility forces L₀=0 for **every such lattice**.
This does not settle an invisible 583 in the other branch or all
possible generic central orbits.

## C. Controls

Sol turn 01a275a3-8ba2-76f0-809c-b924e87a7763 checked the bounded-label
argument and corrected the final coordinate of the common D5 type.
Sol review 01a275a0-6cf4-74f3-8815-bd5df4b9eb81 checked the pair
construction and the distinction between ranks, with the parity
choice made explicit above. [ten_pairtower.rs](ten_pairtower.rs)
uses a normalized two-dimensional Witt block and twice the
normalized blade for the mixed convention. It verifies the shift
and reconstruction at nine integers (degree at most three), the
associated rank, and all 84 contraction outputs with six basis
preimages each. [Log](ten_pairtower.log). These are representation
and arithmetic controls, not a field coefficient simulation.
