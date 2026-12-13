# Lifting the count-five detector by compact Reynolds projection

**Yes, as a factored exact evaluator.** The archived 44-address
equation detector gives the missing residue covector when preceded
by the count-five projection on the actual active Morita corner
and its **compensated** compact Reynolds projector. This is not the
same as applying those addresses directly to a raw marked cochain.
The result is a full-domain functional specified by composition,
not a materialized list of all raw addresses after projection.

## Domain, annihilation, normalization

The pinned detector is
p05_117_raw_count5_detector_20261209/first-equation-detector-v2.json,
SHA 526749d0732907081c0909aeeb6dccdfb833672f57683eb4f492b35e3f33f10b.
It acts on the evaluated **ordinary gravitational** degree-four,
radical-count-five, compact Spin(9) singlet in the active Morita
multiplicity, in the physical parity sector. Here count is
r+16−popcount(m) in its increasing dual exterior mask. Its
annihilation test covers all 73 rational degree-three sources
in this same ordinary singlet/count block, not only 48 incoming
pivots. The exact character and orbit checks make the evaluated
columns complete for this block. Each of its 44 signed
coefficients is the literal rational num/den in literal_read;
the stored modular residue is not used.

For an input y in the residue equation corner take its ordinary
image by I⁴→A⁴, extract the active Morita coordinate, retain count
five and the certified parity, and apply compact Reynolds Π.
Use the compact action on Hom_Cl(U_active,A^g), i.e. subtract
the active Clifford implementer from the **total** compact
action before using the matrix unit as coordinates. Raw total
compact action need not preserve a chosen left primitive idempotent.
This compensated action does preserve the corner and intertwines D0.
The parity selection is the one in the archived ordinary frames;
D0 changes raw ghost parity as in those frames.

At zero normal parameter every D0 from the selected pullback
is an **ordinary ambient boundary**, even when a representative
has a nonzero relative slot: J→A is a chain map and in degree
four the relative module is zero. At fixed k the ordinary D0
preserves count: λ_rad∂θ_rad replaces one radical label by one
radical label, and the other non-Koszul term uses only active
labels. The ordinary coefficient ideal is homogeneous for the
same count. Thus other source counts cannot hit the detector.
Compact equivariance and reductivity give Π D0=D0 Π in the
ordinary active multiplicity. The projected boundary belongs
to the complete 73-source block already annihilated. This proves
annihilation of all reduced selected D inputs without reconstructing
their matrices or assuming all selected inputs are themselves singlets.

For the marked partner w=D(δz)/δ (with the actual gauge and
relative corrections), the archived marked field residue is
the normalized ordinary field class, not just a nonzero vector.
Bockstein naturality along J→A identifies the **ordinary cohomology
class** of w residue with the normalized ordinary first-equation
anchor. The active Morita map identifies its one physical corner
with the compact singlet; count of this class is five because the
normal derivative raises the physical field count three by two.
Reynolds and count projection therefore preserve that class.
The already authenticated value of the detector on the anchor
is exactly 1, hence it also reads w residue as 1 in the matched
signed marking. No equality of raw w coefficients with the
ordinary anchor, and no new wave row, is used. The anchor is
p05_117_vertex_count5_bockstein_20261209/first-equation.tsv,
SHA b471d8f48212bc03b993a8dc6c0b281e201a467028be0e707adaa3ecd375ff2b.

## Signed exact evaluator prescription

1. Apply the fixed active coordinate extraction and the count/grade
   pruning above **on cochains**. Act on the resulting vector by
   Π=∏_(q in Q)(q−C4)/q, where C4 is four times the compact
   quadratic Casimir of the compensated action. In orthonormal
   compact vector axes C4=−4 Σ_(a<b) J_ab² with J_ab the unit
   infinitesimal rotations. If a source operator is 4J_ab,
   use −Σ(4J_ab)²/4, not −Σ(4J_ab)².
2. detector-plan.rs emits a conservative exact spectrum Q, with
   nonzero factors q and signed C4 numerator coefficient −1.
   In doubled B4 weights ν, the eigenvalue is
   Σ_i ν_i(ν_i+(14,10,6,2)_i). The bound 13 on |ν_i| uses four
   lambda factors, at most five radical exterior factors, and
   right-spin weights at most four (half a sum of eight doubled
   active spin-label weights). The code includes every dominant
   integral or half-integral weight within the bound. All
   nontrivial irreducibles have positive eigenvalue and the
   trivial ones eigenvalue zero. Consequently this rational
   polynomial is exactly Reynolds on the required cochain
   module, even if many of its listed eigenvalues do not occur.
   No elimination or physical coefficient enters the plan.
3. Evaluate Π's output at λ=e₀+e₇+e₂₄+e₃₁ with the native
   right mask and increasing dual exterior convention, and sum
   the 44 signed num/den coefficients times those coordinates.
   Apply neither a second orbit factor nor a second parity sign.
   For a marked equivariant source map, the preexisting Schur
   trace can implement this singlet extraction with its own signed
   PBW roots; that shortcut is not a substitute for Π on a
   general off-shell input.

This provides an exact finite evaluator as a polynomial in the
existing signed Lie action and the stored coefficient read.
The Casimir plan is executable source-only; the full functional
was not expanded or applied to any new raw cochain. In the pinned
root chart use the same active basis and constant coefficient
frame to extend this residue functional regularly on eI⁴, restrict
to eS and rescale by its value on w (a unit). Then
ℓ_F=ℓ_S D/δ is regular on eF and gives the matched active retract
from the earlier source audit. The opposite signed marking and
noncollinear transition still require their own evaluation before
claiming literal overlap coherence. No new rank or wave rows.
