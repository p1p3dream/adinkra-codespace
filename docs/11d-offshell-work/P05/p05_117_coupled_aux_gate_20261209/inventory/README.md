# Generic invariant Hom and pairing inventory for the actual 117

This inventory concerns strict generic charge and connected
little-group intertwiners, with the opposite-momentum parity
convention already bound for the selected module. It is neither
a classification of auxiliary superfields nor an integral
regularity/pairing test.

## Sources and actual multiplicities

The [standalone certificate](../../p05_full32_standalone_117_irreducible_wave_carrier-20261205.md)
and archive SHA a1aaca4d… bind the specific single117 column. The
archive members representation/characters.json and
representation/audit.md distinguish the full charge-commuting
Casimir-117 bin from its chosen rational simple. Over the
quadratic splitting field, the selected module is
\[
 L_{65536}\otimes (V_{560,+}\oplus V_{560,-}),
\]
with one copy of either doubled highest weight
\((3,3,1,1,\pm1)\). They are Galois-conjugate and
inequivalent in the split connected \(D_5\) group. The actual
117 bin has 25 copies of **each** geometric sheet: the
independent audit proves the 25 compact odd vectors span
independent selected lines in each absolute sheet, and the
raw upper multiplicities are also 25. Outside this bin only
the [raw covering character](../../p05_full32_cartan_plus_factor_filter-20261204.md)
is available in general. Its 92 spinorial labels in the
geometric-even packet and 102 tensorial labels in the
geometric-odd packet are covering-packet labels, not an
assertion that both packets are present on the chosen trait
or that all their multiplicities survive incoming gauge.
The two geometric cover dimensions are each 36,700,160
before restoring the left Clifford factor.

## Complete generic inventory on this bin

With one split Clifford simple factored out, ordinary
\(D_5\) contragredience changes the sign of the last
highest-weight coordinate. Transporting the opposite
argument by the actual normalizer contributes the
reflection automorphism that changes the same sign.
The two together make the form **same-sheet diagonal in
the transported frame**. In a common untransported
orientation, ordinary duality alone instead exchanges the
560 labels. These are different coordinate statements.

The [generic opposite-sign construction](../../p05_117_kinetic_test_20261209/generic/README.md)
binds the oscillator factor, the equation parity shift,
and the fact that graded opposite reciprocity becomes ordinary
symmetry in that transported frame. The twisted geometric
Schur form is symmetric. One way to see the sign is to take
the lift of the \(D_5\) longest Weyl element reversing four
orthogonal axes: its square is \(+1\), and it commutes with
the last-axis reflection. The nonzero highest-to-lowest
matrix coefficient is therefore symmetric. This argument
applies individually to each matching geometric type; it
does not identify arbitrary auxiliary opposite charts.

Parity also has to be checked in the **joint** representation.
The rational normalized Clifford volume \(P_{\rm osc}\)
implements the grading automorphism of the charge algebra
(split hyperbolic oscillator convention) and is invariant
under the connected little group. Both it and physical
parity \(P_{\rm phys}\) anticommute with odd charges.
Their product is an involution in the ordinary joint
commutant of the rational selected simple. That commutant
is the quadratic field, so this involution is a scalar
\(\pm1\), with the same sign on the two conjugate absolute
sheets. The sign depends on the reference oscillator
orientation; it must not be read off from the auxiliary
right Fock label or from the compact odd scalar normalization.
For the same actual field presentation, fixed Spin central
character on \(L\) and on each geometric 560 makes the
relative sign the same on its 25 copies.
For an auxiliary with a differently declared grading the
test is equality of this relative sign, not equality of
its printed Fock label.

Thus the exact dimensions over the invariant function field
are as follows. Split block counts descend linearly, so a
total in both sheets is the field dimension, not a further
factor of two.

| Generic space | Dimension |
|---|---:|
| Even joint endomorphisms on selected single117 | 2 |
| Odd joint self-intertwiners on selected single117 | 0 |
| Even reciprocal opposite forms on selected single117 | 2 |
| Even joint Hom between selected copy and the actual full 117 bin, either direction | 50 |
| Even joint Hom between selected copy and the quotient by that selected copy, either direction | 48 |
| Unrestricted even opposite forms on actual full 117 bin | 1250 |
| Even reciprocal opposite forms on actual full 117 bin | 650 |

The alternating multiplicity sector of dimension 600 in the
last case is not reciprocal; it is only a transpose decomposition
control. These descriptions use matched generic \(D\) to
identify the equation representation; an integral equation-to-dual
unit or a successful ordinary first normal does not follow.
Likewise positive/negative norm frames are not identified by
coefficient conjugation in place of the prescribed linear
opposite dual.

## New compact-to-generic exclusion screen

The [checker](src/main.rs) independently applies the orthogonal
interlacing ranges and Weyl dimension formula on all 194
published raw labels. It finds
\[
 560_\pm\downarrow\operatorname{Spin}(9)=128\oplus432,
 \qquad
 144_\pm\downarrow\operatorname{Spin}(9)=16\oplus128 .
\]
Hence a 144 multiplicity has a one-dimensional compact
cross Hom to a 560, even though **no** such map intertwines
the charge-commuting \(D_5\) action. More broadly, 26 of the
92 geometric-even covering labels overlap the compact
128 or 432, with upper multiplicity-weighted compact Hom
dimension 624 from one 560 sheet. The other covering
packet has zero such overlaps. Only the two 560 labels
survive the generic \(D_5\) cross test. This is a
representation-only control, independent of any previous
selected pole or pairing rank tests.

For reference, the raw even/odd cover envelopes of generic
unrestricted opposite forms are 16,564/16,560 and those of
symmetric transported forms are 8,734/8,754. These are
sums of \(m_\lambda^2\) or \(m_\lambda(m_\lambda+1)/2\)
over the respective **covering** packets, not measured
actual gauge-quotient counts.

## Arbitrary auxiliaries: what is not enumerated

If an auxiliary regular presentation has a specified generic
strict charge-commuting split multiplicity module, its
direct even cross blocks with selected 117 require a matching
560 highest weight and matching relative parity after the
same opposite dual convention. A compatible auxiliary
multiplicity \(m_\pm\) provides \(m_++m_-\) split cross
directions before imposing any integral constraint.
For a rational Galois-stable compatible auxiliary sector
the two multiplicities agree. In particular an auxiliary in
a disjoint **generic** type has no strict generic cross block,
even if its compact restriction or null active simple overlaps.
This statement is about maps between specified separate
generic summands. It does not prohibit a regular nonsplit
lattice, altered charges, or an altered quotient.

No archive here supplies a complete list of arbitrary auxiliary
representations, their relative parities, gauge quotient,
saturated lattices, exact paired normalizers or allowed
off-shell deformations. The [coupled ordered-product gate](../theorem/README.md)
must be applied only after those data or its independent
regularity hypotheses are supplied. One cannot promote the
raw scalar covering envelope into such a list. The
[exact inventory](inventory.json) computes only the advertised
character screen; no physical reads, actual paired residues,
new auxiliary realization or old rank replays were performed.
