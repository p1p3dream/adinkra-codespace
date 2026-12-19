# Constrained test: one linear lifting space and two nonvanishings

This is a necessary **and sufficient** reformulation of the *incoming*
problem in [UNIVERSAL](UNIVERSAL.md), retaining its first symbols,
nonzero parameter arrow and formal conventions. It is not a sufficient
test for an action or for the wave spectrum. Put u=2³² and write

    C₂ --d₂--> C₁ --d--> C₀ --π--> N

for the end of the reference resolution. The ranks over H at C₁ and
C₀ are 517 and 5632. Given a proposed generic component rank r after
gauge, the following test uses a new **T-free**, strict H module K
of rank 486u+r. It need not be H-free. The test does not assume that
any such K with the specified maps has been found at smaller rank.

For fixed K solve the linear equations on an even Spin-equivariant,
T-linear map t:C₀ -> K:

    (Q_K t - t Q₀) d = 0                 for all 32 labels.

Use the actual signed actions making d an intertwiner. At the vertex
let ω be the top exterior word. In the solution space test that neither
of the following restriction maps is identically zero:

    t mod m on ω ⊗ 1408,     t mod m on ω ⊗ 4224.

These are the two irreducible components of ω ⊗ Γ₃, not two arbitrary
matrix entries. One highest vector per component suffices. The two
nonvanishings need not use the same solution: over the infinite ground
field two proper linear subspaces cannot cover the space. The equations
are over the formal ring, not just the vertex. Finite-jet failure can
rule a candidate out; success at one finite jet does not prove lifting.

## Necessity

Take f:M -> N from UNIVERSAL. Add the full cover C₀ with sign minus:
K consists of (m,c) with f(m)=π(c). This sequence splits over T by the
same argument there, including for this nonminimal supplement. Its
rank is r + (5632-5146)u. Choose a T-retraction onto K and restrict it
to (0,C₀) to get t. On im d this is literally c -> (0,c), hence it
commutes with charges there. It is injective on the vertex image of d.
That image contains ω ⊗ Γ₃: multiply the first exterior relation by
the complementary 31 letters to isolate each λ_i times a quadratic.
This proves necessity even for an infinite H-resolution.

## Sufficiency and why no extra first-jet rank test is missing

Write B₀ for the image of d at zero. Define B₁ inside C₀/mC₀ as B₀
plus the span of coefficients of d(x) at order one for all x with
d(x) in mC₀. Equivalently this is B₀ plus all stacked first-symbol
outputs modulo B₀. The subspace is charge stable: apply a charge to
such a d(x), use intertwining, and note that differentiating the
charge contributes zero on the vanishing constant. For exactly the
same reason (Q_K t - t Q₀)d=0 implies that the reduction of t on B₁
intertwines the exterior charges. This is **not** assumed on all C₀.

Any nonzero kernel in B₁ meets the socle of the exterior module
C₀/mC₀, by nilpotence of the positive exterior ideal. That socle is
precisely ω ⊗ Γ₃. The two nonvanishings give injectivity there by
irreducibility and inequivalence. Consequently t is injective modulo m
on the entire B₁.

To pass from this observation to a formal map use the reference
[underlying comparison](../../../../adynkra-11d-finite-koszul-comparison-20260913.md).
In a T-basis obtained by minimizing the full complex and then truncating,
im d lies in the direct summand B consisting of unit-pair outputs and
the ordinary 583 field slots. Its reduction is exactly B₁: unit pairs
supply B₀, and symmetric, exterior and spinor gradients jointly span
all 583 by taking coefficients. No auxiliary slot is needed, even at
higher order, **because this is the reference complex**. This step is
not justified by the first symbols of an unknown complex alone.

Since t|B is a split inclusion over T, take a T-linear s:K -> C₀ with
s t|B = identity. Thus s t d=d. If an H-linear return is wanted, take
the top PBW coefficient of each coordinate of s and coinduce it to
β:K -> C₀. Since t d and d are H-linear, β t d=d follows by uniqueness
in the coinduction adjunction. No assertion that β t is the identity
elsewhere is needed.

Replace C₀ by K, and d by t d, keeping the entire earlier resolution.
This is an H complex by the displayed equations. It is exact at positive
indices: ker(t d)=ker d by the return map. Over T the only change to the
minimized gauge presentation is the number and representation of surplus
free fields, since t|B splits. The cokernel has generic rank r. The
chain comparison with identity in all positive degrees and β at index
zero is an isomorphism on positive Tor (the kernels at index one
modulo m agree by injectivity on B₀). In particular the required
spinor-to-two-form charge is retained. This proves the converse.

## Size and next test

The vertex constraints force an injection of an exterior module of
dimension 486u - 88 + 583 = 486u + 495. In this full-cover pullback the
quotient by this submodule has dimension r-495. The 583 here only
counts stacked symbol slots. The entire test would be vacuous without
the size target: K=C₀ and t=identity pass at the reference rank.
If K is H-free and r is smaller than the reference, the test cannot pass:
β t d=d, and for an H-linear t d one can instead use the finite
incoming classification to rule this case out. The real search is
for T-free, H-nonprojective K. [Old minimal](OLD-MINIMAL.md) shows why.

There is also a direct computational simplification. Solve first for
T-linear maps (t on the ordinary slots and on the unit outputs only).
Each Q_K t d = t d Q₁ uses only these columns. Redundant ambient
columns do not enter. No numerical zero may be assigned to an
unavailable charge action on K.
