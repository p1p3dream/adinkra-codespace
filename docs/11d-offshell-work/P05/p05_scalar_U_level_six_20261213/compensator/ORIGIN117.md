# What extending the pinned carrier would cost at zero momentum

**Conditional obstruction.** If the generic field quotient in a regular
linear eleven-momentum complex has precisely the massive character of
[one standalone 117](../../p05_full32_standalone_117_irreducible_wave_carrier-20261205.md),
then its literal zero-momentum field cohomology has dimension at least
**457,600** under the hypotheses below. In particular it cannot have the
ordinary 583. This does not require the ordinary gauge resolution or an
invariant kinetic pairing. It does require retaining the specified
massive rotation character, not just its rank.

Work over characteristic zero after complexification, equivariantly
under algebraic Spin(11), locally at the origin. Take finite component
lists and regular maps

    gauge parameters --G--> fields --D--> equations,     DG = 0,

with free raw fields. The equation target after restriction to the
generic non-null line p=t e₀ must be torsion-free over its local DVR.
A free list suffices. Reducibility of the parameters is unrestricted.
On this line require that the generic quotient by im G have character

    χ = Λ•(16) ⊗ (560+ + 560−)

under Spin(10), using doubled highest weights (3,3,1,1,±1) for the
two 560s. This is an explicit hypothesis on a proposed extension,
not a construction of global maps from a pinned family. Dimension
is 73,400,320. Write V₀ for fields(0)/im G(0), H₀ for ker D(0)/im G(0)
and I₀ for im D(0). These are literal specialized spaces.

## Why the physical bound is stronger than the gauge loss

By [line saturation](../spinor/VERTEX.md), the reduction of the
saturated gauge image modulo the actual specialized gauge image is a
Spin(10) representation E. Its dimension is the rank lost by G.
The quotient by the saturated image is free on the line. Hence

    Res V₀ = χ + E,     E ⊆ Res H₀,     Res I₀ ≤ χ.

The inclusion holds because D kills the saturated image by torsion
freeness of its target. The final inequality is coefficientwise:
V₀/H₀ = I₀. We never subtract E as a Spin(11) subrepresentation.
The last two assertions need not hold for a target with line torsion.

At doubled first weight 11, χ has just the Spin(10) labels
(11,3,1,1,±1), once each; there is no higher weight. Indeed the
top of the exterior factor has weight 8, transverse trivial: fill
exactly the eight positive-first slots. The top tails of the 560s
are therefore unchanged. [Direct tensor calculation](face117.log).

No irreducible of I₀ can supply either required label. Its first
coordinate would have to be 11, since anything larger already exceeds
χ. By interlacing it must be (11,u,v,1,1) with u odd from 3 through 11
and v=1 or 3. But for v=1 it also supplies (11,1,1,1,1); for v=3
it also supplies (11,3,3,1,1). Neither is in χ. Multiplicities
cannot cancel in I₀. Thus **H₀ must cover the required label**.

Any Spin(11) summand supplying it has weight (h,u,v,1,1) with
h ≥ 11 odd and the same ten possibilities for u,v. Larger h only
increases the first Dynkin label and dimension. At h=11 the least
cost is 457600 at (11,3,1,1,1), by [Weyl dimension](face117.rs)
and independently [summing every Spin(10) branch](face117_check.rs)
([ten checks](face117_check.log)). This bound is not asserted sharp.

## A separate exact minimum for the character relaxation

Without using D, minimize dim E over actual outer-invariant Spin(10)
characters such that χ+E is the restriction of an actual Spin(11)
character. The minimum is **58,672**, so dim V₀ ≥ 73,458,992.
Only this character optimization is sharp; it does not construct a
module, complex or spectrum. In particular the smaller number cannot
be used in place of the physical lower bound.

Let L be inverse branching on outer-invariant characters. For a doubled
dominant weight w, the coefficient (L E)_w receives contributions
only from μ=w+2ε dominant, ε five bits, with sign (-1)^|ε|.
The multiplicity of a last-sign pair is counted once. This is the
short-root denominator formula in [the first-slice proof](../first_slice/README.md).
For nonnegative prices p_w satisfying

    ∑_w p_w (L orbit_μ)_w ≤ dim orbit_μ

we have dim E ≥ p·L E ≥ −p·L χ. [Certificate](sharp117.log) rows
are w, proposed multiplicity of orbit_w in E, price p_w, and
coefficient of Lχ. All unlisted multiplicities and prices are zero.
The [generator](sharp117.rs) successively repairs the highest remaining
negative coefficient, then makes the used columns tight. Greed alone
is not a proof. The [verifier](sharp117_check.rs) recomputes χ using
the other chirality, subtracts actual interlacing rows, verifies
nonnegative lift and complete rebranching, and checks all 74 affected
orbit columns. All nine used columns are tight; deleting any one copy
breaks feasibility. [Equal primal and dual values](sharp117_check.log)
certify the optimum. The seven-negative-row [preliminary bound](excess117.log)
of 56678 is superseded, not additive.

## Why taking a saturated submodule is not a gauge reduction

For a finite equivariant local momentum module P write
e(P)=dim(P/mP)−rank(P) ≥ 0. The same character bound applies to this
excess for any P with the specified generic character, by taking a
finite equivariant free presentation. In the ordinary metric setting
[positive Tor gives e(M)=98−11+1=88](../minimal_tower/COMPONENTS.md).
For an exact sequence 0 → A → M → C → 0, tensoring with the residue
field gives

    rank(Tor₁(C,k) → A/mA) = e(A)+e(C)−e(M).

If either A or C is one complete generic 117 of the indicated character,
the connecting map has rank **at least 58,584**. Even splitting merely
as momentum modules is impossible. For a torsion-free reflexive M a
rational equivariant projector to that inventory cannot be regular at
every height-one prime: otherwise extension by intersection would split
M at zero. This last inference requires reflexivity. No pole order or
general impossibility of nonsplit gauge quotients is inferred.

The 256 states on the nonzero null orbit and the matched-image defect
329273 remain separate. The bound does not assign the selected raw
spectrum in the absence of actual vertex maps. It is not a universal
off-shell no-go or an irreducibility proof.
