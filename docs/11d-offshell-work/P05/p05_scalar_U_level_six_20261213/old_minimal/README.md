# Does the opposite determinant test reject 4D N=1 old minimal?

**No.** The physical null kernel consists of two active simples of dimension two. The ordinary determinant order is four. This passes the four-dimensional congruence and does not assume that counting 12+12 fields determines the physical kernel.

## Inputs and normalization

Use the linearized old-minimal action of [Gates, Kuzenko and Phillips, equations (1), (6), (12), (13)](https://arxiv.org/pdf/hep-th/0306288#page=5), not the gauge count alone. Complexify independent conjugate fields. Take the [archived superspace generators](../../p05_117_transverse_restriction_20261212/regular/controls4/gauge.rs), with two undotted and two dotted coordinates. For p=diag(1,t) with t a uniformizer, Q=∂θ+Bθ and D=∂θ−Bθ, with B off-diagonal p and its transpose. Here t=0 is a **nonzero null** vector. Opposite p uses −p, not t→−t. Treat the two chiral compensators in their four-dimensional bases with unit leading coefficients. The field space has dimension 64+4+4=72, and the gauge image has rank 48 and a unit 48-minor at t=0. The prior gauge-rank proof gives the upper bound throughout. Thus the raw nonpivot coordinate columns at t=0 provide a regular frame through the normal on the quotient. Spin reversal acts by coordinate signs, so the same columns work at the opposite momentum.

In the code let x,y be negative and positive fields; each contains H and the rescaled chiral slots s and u. Pair by the coefficient of the top exterior word. Raise both spinor indices by epsilon, giving signs +,−,−,+ on the reversed vector slots in row-major order. Write d for contraction of H with its own momentum and c for contraction with the **ordinary** commutator [D,bar D]. The six terms in order are

1. H(x) contracted with (D₁ bar D₀ bar D₁ D₀ − D₀ bar D₀ bar D₁ D₁)H(y);
2. d(x)d(y);
3. c(x)c(y);
4. s(x)d(y)+d(x)s(y);
5. u(x)d(y)+d(x)u(y);
6. s(x)u(y)+u(x)s(y).

Their relative coefficients are (6,−12,−1,−4,4,2). In these conventions multiply by −1/48: the first three are −1/8, 1/4, 1/48, with the factor two from the dotted square, the Fourier convention i∂=p, and integration by parts in the two divergences. The compensators in the action are −s/6, −u/6 with the square factors absorbed. Polarizing the mixed term and −3 times the compensator product gives 1/12, −1/12, −1/24. No projector with inverse d'Alembertian is used. Independently, old.rs solves for the six coefficients from gauge annihilation at the non-null reference: the nullspace is one-dimensional with exactly these ratios.

## Direct test

[old.rs](old.rs) checks the left and right gauge radicals, graded reciprocity, the two-sign spin identification (−I,+I) in SL(2)×SL(2), and K Q₊=(P Q₋)ᵗK on the constrained raw 72 coordinates. Its six individual sign mutations and the ungraded transpose fail. The constrained basis has degree at most two in t; the action on fields at most four, coordinate gauge maps at most three and charges in this basis at most three. In fact the evaluated K has degree at most four: H has no compensator basis factors, d has degree one, c at most two, and each compensator at most two. The tested products have degree at most seven, so the eleven integer samples are sufficient. Reversal on gauge parameters is also fixed by the parity of the undotted word and the spinor slot; this follows directly by conjugating D.

[Exact output](old.log). Each parity block on the quotient is 12 by 12 with null rank 10. Project the derivative from the right kernel to the left kernel dual; the four-point symmetric derivative is exact through degree four. In the actual integer kernel bases and code normalization the two derivative matrices are

    even: [[0,24],[24,0]],   odd: [[0,−12],[−12,0]].

Both are nonsingular. Thus each has ten unit Smith factors and two simple zeros. On the four null solutions modulo the actual gauge image, Q₀ and bar Q₀ each have rank two, anticommute to 2I, and Q₁ and bar Q₁ vanish. The full active algebra is Mat₂; this is two simples, not one. The four physical states count both helicities of the graviton and both helicities of the gravitino.

## Independent determinant check

[component_det.rs](component_det.rs) uses the linearized Einstein and Rarita-Schwinger symbols, not a superspace reduction algorithm. The null metric has paired entries 01 and 23, the covector is (1,t,0,0), and the symmetric and spinor gradients permit deleting the slots h₀μ, ψ₀ without dividing by t. Algebraic auxiliaries contribute units. Up to conventions, the metric symbol is p²h−p⊗v−v⊗p+p⊗p tr(h)+g(p·v−p²tr(h)), v=h·p. The vector-spinor symbol is γ^{[a}γ^bγ^{c]}p_b with the constant invertible spinor pairing stripped off. The [two determinants](component_det.log) are −64 t² and +64 t² in these bases. Thirteen samples certify these degree-at-most-twelve identities. The null ranks are 4/6 and 10/12. A principal-only minor search was insufficient for the stripped spinor pairing; the log records unrestricted pivots and nonzero minors. The separate constants depend on basis, not the orders.

## Parity check and limit

At generic momentum there are four nondegenerate labels, giving simple dimension 4; at nonzero null there are two active labels, giving simple dimension 2. The reversal acts by −1 on creation and +1 on contraction in the chosen hyperbolic pairs. [reference.rs](reference.rs) checks that the complementary exterior pairing is a unit opposite Ward form for both parity shifts and rejects either sign error. A generic Ward ratio contributes a multiple of 4 to ordinary determinant order. Each actual lattice index contributes a multiple of 2 by active reduction, and the two opposite indices agree. The [same index proof](../spinor/NORMAL.md) therefore predicts order divisible by gcd(4,2·2)=4. The measured order is **2+2=4**, not the superdeterminant order 2−2=0.

This is a control for that particular argument. It is not evidence of a universal obstruction to one named supermultiplet. It does not verify a particular 11D gauge presentation or identify the two theories.
