# More odd directions and the choice of invariant subfamilies

For [STRICT-DECISION](STRICT-DECISION.md), outcome irreducible holds only for the saturated criterion over rational T, and the same note shows the selected module cannot be ordinary supergravity through zero while every ordinary-vertex model is saturated-reducible.

## A. Two different changes of test

If a distinguished set of 32 operators still closes on ordinary
translations and the rank test still uses **just those operators
and Spin**, adding further symmetries cannot remove either volume
kernel of a finite visible model. Asking for invariance under
**everything added** is a different question. Here are a no-go and
a counterexample for this second question, both with T-linear
operators. Neither uses a conjecture about a nonlinear action.

## B1. Ordinary additional supersymmetries, and osp

For finitely many spinor sets with odd bracket b_p tensor g, g
a constant symmetric internal pairing, the rank at nonzero null p
is 16 rank(g). The ordinary 256-dimensional wave is invariant if
all these are symmetries of the equations. It cannot represent a
nondegenerate Clifford subalgebra on 32 letters: after splitting,
that would require at least 65536 dimensions. Thus rank(g) <= 1.
With an ordinary first set it is exactly one. The remaining
directions after a constant change of basis are radical. They
generate an exterior ideal and anticommute with the first set,
so their common kernel is nonzero by taking a longest nonzero
word. If any is nonzero it is a proper saturated invariant
submodule (also for extra even symmetries preserving the radical).
If they vanish, the original rank obstruction applies, provided
any additional even symmetries preserve the old charge span and
commute with the spin centre as in [JACOBI32](JACOBI32.md). The
same proof covers any finite odd extension by such an invariant
anticommuting radical. This is not a count for arbitrary brackets.

Uncontracted osp(1|32) itself has **32**, not more, odd directions.
The even sp(32) acts faithfully in its defining odd representation.
A nonzero vector-channel element is therefore not central on the
odd labels. In a T-linear realization with the vector generators
acting by p_i I it would commute with all Q. No nonzero realization
of the stated bracket results: the defining odd module is simple,
so a kernel on odd labels forces all odd operators zero. Equivalently
one cannot identify noncommuting translations with scalar polynomial
coordinates. Compare [Bergshoeff and Van Proeyen, introduction](https://arxiv.org/pdf/hep-th/0003261#page=3)
on contraction versus the original algebra. The contraction with
commuting tensors returns to [BOUNDARY117](BOUNDARY117.md) in
finite rank. Changing spacetime geometry is outside this argument.

## B2. Counterexample if extra generators may be equation-trivial

Use N=A³/D₂A², D=D₃:N -> Y=A⁴, with suspended parity making D even,
as in [OPPOSITE](OPPOSITE.md). The algebraic inputs are the
[ordinary comparison](../../../../adynkra-11d-finite-koszul-comparison-20260913.md),
[torsion-freeness and generic injectivity](ACTUAL117.md) and
[ordinary parent](TWO-KERNELS.md). This is a finite T-module with
rank 5146 times 2^32, ordinary 256 punctured wave and regular
equations with the ordinary 583 at zero. It meets the ordinary H
branch of visibility: the components of D are regular scalar rows
detecting all non-solutions. There are no point-supported fields.

Keep all 32 charges and **their exact vector bracket unchanged**.
Adjoin odd operators for all odd T-linear B:Y -> N, acting by

    field: B D,             equations: D B.

Their simultaneous action intertwines D strictly. They vanish on
solutions and their equation actions vanish on the equation
cokernel. These two triviality conditions define a graded ideal
among intertwining pairs, hence persist for the ideal generated
by the additions. No inverse of D occurs. Use the graded commutator closure
inside pairs of endomorphisms intertwining D, over T, with the old
charge pairs and translations. Jacobi and strictness are literal
matrix identities. This is finite as a T-module by Noetherianity;
the generators B can be taken from a finite Spin-stable generating
space by local finiteness. It is not asserted free with numerical
structure constants. Acting directly after quotient by gauge is
legitimate; maps from the initial free cover to N lift through it.

Over the generic field D is injective. Every odd endomorphism X
of N is B D: define B on im D by X and extend across a graded
complement. This calculation is generic only; Hom localizes here
and polynomial operators suffice to test a subspace. Both field
parities are nonzero. All odd rectangular units and their products
span the full associative matrix algebra, so **no proper nonzero
generic subspace** survives the enlarged test, even geometrically.
An equivariant local idempotent commuting with the enlarged
operators is therefore 0 or 1 by torsion-freeness. The unmodified
first normal and ordinary H are retained since D did not change.

The enlargement genuinely fails the span requirement. For example,
the anticommutator of opposite odd matrix units on a single even
and a single odd basis vector gives the sum of their two diagonal
projections. Choose an invertible old Q and a pair not invariant
under Q (take the odd vector outside the line of the image of
the even vector). The commutator with Q is nonzero of rank at
most four. But any nonzero old label gives rank at least half
the total: the square is scalar, and for a null label the bracket
with a partner gives a contracting homotopy. The new commutator
cannot belong to the 32-dimensional span. The argument takes
generic combinations of added generators, not a new nonlocal
field law.

Thus unconstrained enlargement can make the rank test vacuous as
a physical discriminator. These extra maps are **not** new
physical supersymmetries. They were independently adjoined,
not generated by the original 32 alone. This does not construct
a prescribed simple spacetime algebra, or settle all extensions
generated solely by deformed 32 operators. It is unrelated to
replacing the original brackets by closure modulo equations in
[EQUATION495](EQUATION495.md).

## C. Controls

[ten_extras.rs](ten_extras.rs) tests the count, the associative
matrix-unit span and the low-rank commutator in a small graded
model, not the huge parent itself. The proof uses generic
injectivity, not a numerical extrapolation. The unchanged parent
and the two old kernels are upstream inputs; no wave job was
repeated. Sol turn 01a275a6-0300-7680-8535-c1fe93d31890 checked the
matrix-unit argument, the span failure and the scope.
