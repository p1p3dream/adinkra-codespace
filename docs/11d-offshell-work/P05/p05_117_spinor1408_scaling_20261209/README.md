# Bottom spinor 1408: one 40-coordinate null-read test

This is a characteristic-zero reduction for the actual selected standalone 117. It uses the archived [selected-source transport](../p05_117_selected_four_input_joint_pilot_20261208.md), [generic character](../p05_117_generic_bottom_characters_20261209/README.md), and [ordinary count grading](../p05_117_selected_two_column_null_exclusion_20261208.md). No seed or detector construction is used.

## Input and its boost grades

Let V be the ambient 11, Σ the rotation spinor, and U the transverse space perpendicular to k and ell, of dimension nine. Use `T = ker(γ: Λ²V ⊗ Σ → V ⊗ Σ)`, with `(γX)_b=Γ^a X_ab`. The gamma-wedge followed by gamma contraction has eigenvalues 9 and 20 on the gamma-traceless and gamma-trace parts of the target, by Clifford anticommutation. The contraction is thus onto and the kernel has dimension 1408, with highest weight (3/2,3/2,1/2,1/2,1/2).

Normalize the boost H with Hk=k and Hell=−ell; denote its input weight by μ. The transverse vector has weight zero and the two 16 spinors have weights ±1/2. Restricting `(Λ²V − V) ⊗ Σ` gives:

| μ | Compact Spin(9) types of T |
|---:|---|
| −3/2 | 128 |
| −1/2 | 16 + 128 + 432 |
| +1/2 | 16 + 128 + 432 |
| +3/2 | 128 |

At an extreme the virtual factor is (9−1) times 16; at an intermediate weight the vector terms cancel, leaving Λ²(9) times 16. Gamma contraction splits the latter into 16, 128, and the gamma-traceless two-form spinor 432. These eight compact irreducibles give eight highest inputs for exact raw checks.

Use the negative extreme `v*=ell ∧ u`, for a transverse gamma-traceless vector-spinor u with Γ(ell)u=0. The ordinary polarization contraction `i_k v*=u` has nonzero class in the transverse 128 quotient: Γ(k) is raising and its image is the other spinor half. This is not a literal pure-spinor normalization computation. Equivalently the negative extreme is the 128 in the coinvariants of the actual null-vector stabilizer; no other compact input contributes to equivariant evaluation on the ordinary 128 fibre.

At non-null momentum the generic little group splits T as 144+ + 144− + 560+ + 560−. The four components have total selected Hom dimensions 15, 15, 25, 25, respectively. An ordinary generic contraction only sees 144±, but one cannot remove 560± from the regularity test. In fact v* projects nontrivially to all four of their compact 128 components. To see this, decompose `X=p∧φ+β` with both β legs p-transverse. Here φ= `i_p X/(p,p)` is gamma-traceless and `γ_trans β=−Γ(p)φ`. The lift of a 144 chirality has `β=−(1/8) Γ_trans∧Γ(p)φ` because the transverse gamma trace of a gamma wedge on a gamma-traceless vector-spinor in dimension 10 is 8 times that vector-spinor. For v*, both chiral components of φ are nonzero: Γ(p) interchanges the null spinor halves, so a nonzero lower-half polarization is not a single generic chirality. Each displayed 144 lift has a nonzero component with both β legs in the transverse nine, since gamma trace there of the gamma wedge is 7 times the nonzero Γ(p)φ. The original v* has no two-transverse-leg component. In each chirality the 560 component must therefore cancel a nonzero term. This shows possible source participation, not nonvanishing of any physical row.

## Scaling and descent

At δ=t² let `B_t k=t^(-1) k`, `B_t ell=t ell`, and fix the transverse vectors. Then `p_δ=t B_t p_1`. The archived selected equation space satisfies `E(p_δ)=T_t E(p_1)`, with `T_t` acting by `t^d` on physical radical count d. This is the selected-copy conjugation induced by the literal seed and its charge/rotation generators, not a claim about arbitrary raw arrays. The family
`F_δ = t^(-7/2) T_t F_1 B_t^(-1)`
is a convenient reference-frame convention. The combination of the input spin lift and its prefactor acts on grade μ by the integer Laurent exponent `μ−7/2`, so use this combination directly and avoid choosing a fourth root of δ. Thus the (μ,d) raw component carries `t^(d+μ−7/2)`.

Changing the sheet t to −t acts on the reference Hom by `J(F)=S F A`, with S the actual raw sign `(-1)^d` and `A|μ=(-1)^(μ−7/2)`. This is a rational involution: an equivalent expression for A is i times the inverse spin lift of B_−1 when √(−1)=i is used for that lift. The input and output maps implement the same generic little-group reflection (the normal n changes sign and the transverse space stays fixed). In particular J exchanges each of the two 144 chiral components and each of the two 560 chiral components; it acts on the actual selected Hom by the archived raw reflection of the cyclic copy. Its eigenspaces have dimension 40 each, with contributions 15 from the 144 pair and 25 from the 560 pair. These are dimensions of reference directions, not ranks of physical pole constraints. One can use the + sector as it stands and t times the − sector, with arbitrary coefficients in Q(δ). Changing the temporary split-root or spin-lift signs only changes this presentation; the raw criterion uses the rational involution and integer exponents.

For the + sector pole inequalities are explicit. Its parity on an input of grade μ is the parity of `7/2−μ`, and at invariant coefficient order n the exponent is `d+μ−7/2+2n`. A negative exponent is a necessary **zero-coefficient equation**, not an assertion that these coefficients already vanish:

| μ | d parity in + sector | Forbidden d at n=0 |
|---:|---|---|
| −3/2 | odd | 1, 3 |
| −1/2 | even | 0, 2 |
| +1/2 | odd | 1 |
| +3/2 | even | 0 |

For the − sector use the opposite d parity and add one to the displayed exponent, because of the t needed for descent. Distinct raw grades and parities cannot cancel; neither can different invariant orders on a fixed grade and count. The table therefore tests the same constant 40-vector in 12 compact highest-input/count blocks. It is a block prescription, not a 12-row scalar matrix.

## Necessity and sufficiency

The archived divided normal identifies the ordinary degree-four fibre with the full active charge orbit of a nonzero count-five wave. At null both the differential and active charges preserve d, and that orbit spans all 256 ordinary wave classes. Hence 128 as well as 84 is detected only at d=5. This premise concerns the actual matched ordinary comparison and is stronger than a dimension count in the Cartan quotient. In the above convention the normalized read on v* can only see the **constant coefficient of the 40-dimensional + sector**: d=5 gives exponent zero there, and the − sector has even d on v*. A regular solution, even if its generic coefficient vector has negative Laurent orders, can be replaced by this constant coefficient of the + sector without changing the normalized read. That coefficient separately satisfies the table because the other orders and the opposite parity do not enter the same raw Laurent coefficient.

Conversely, under the same selected-copy and generic-shell descent hypotheses, vanishing of **every raw component** in the displayed negative blocks suffices for regularity of this constant + coefficient. Compact equivariance extends the tests from the highest input in each listed irreducible to the full input. The [raw-trait descent argument](../p05_117_selected_four_input_joint_pilot_20261208.md) then gives regularity on an invariant neighborhood, and generic closure in the actual selected image extends. It remains necessary to show a nonzero ordinary 128 class at count five, not just a nonzero raw representative or a surviving kernel. Neither the counts nor equivariance furnish that final read or an immediate no-go. The bottom-four-form exclusion is compatible with the odd bottom surviving; the charge image of bottom 1408 can reach the next 84, not the excluded bottom 330, as in the [charge filtration](../p05_117_wave_vertex_charge_filtration_20261209.md).

The [vacuum and center calibration](vacuum-center.md) separately tests the two paired bottom and top Fock-degree directions.
