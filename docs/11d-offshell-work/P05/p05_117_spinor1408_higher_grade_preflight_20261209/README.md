# Cheapest new creator grade after the j2/j14 pair

This is a source-only preflight. It proposes an explicit nonzero j4 map and a good-prime control. It does not claim a native physical nonzero coefficient, a rank increase, or a regular solution.

## Particle-hole comparison

In the normalized native graph polarization let C_i and B_i be the creators and their duals, with {B_i,C_k}=δ_ik. The sheet reflection reverses the radical letters and fixes the active letters. It takes creators at c to minus the creators at −c, and takes normalized duals at c to minus those at −c. At fixed c, the opposite-polarization creators and duals are scalar multiples of the old duals and creators, with reciprocal factors and reversed indices. Therefore N(−c)=16−N(c), for N=Σ C_i B_i, and the reflection interchanges P_j and P_(16−j). Taking the corresponding J-even descended direction pairs j2 with j14. An unpaired j14 source at fixed sheet is a valid split Hom direction; it is not a second independent family after descent, and arbitrary j14 raw coordinates are not equal to j2 raw coordinates. Distinct raw coordinates can impose distinct equations on the same paired unknown.

The [archived degree counts](../p05_117_generic_bottom_characters_20261209/results.txt), summed over both geometric halves at one fixed polarization, are 2, 8, 13, 12, 10, 12, 13, 8, 2 in even grades 0 through 16, with every odd grade zero. Hence the next unrepresented pair by minimum creator count is j4/j12. This is not a claim that a new independent j2 Hom within its eight-dimensional space is more expensive than j4; if j2 is only partly sampled, finish cheap j2 directions first. The j4 pair has thirteen split j4 directions, not fourteen.

## An explicit nonzero same-chirality j4 source

At reference p=k−2ℓ write W=p⊥. Let τ be Clifford trace on W-two-form spinors, γ the W-vector trace, and J_W the wedge by metric-raised Γ. Define the equivariant projectors

    Π144 = 1 − γ#γ/10
    Π560 = 1 − J_W τ/8 + J_W γ#γ τ/144.

For α in Λ³W, define B_α(v)=Π560(ι_v α) as in the qualified degree-two source. Define A_α(X)=Π144(α contracted against the two vector slots of X), with the normalization in which α=e_i∧e_j∧e_k contributes the e_i component (e_j·e_j)(e_k·e_k)X_jk and its two cyclic terms. All contractions use the marked metric. If α_d is an exterior vector basis and α^d its metric dual, and E maps Λ³W to the native creator-pair space using the exact pair120 table, then one candidate is

    F4(X) = Σ_(d,e) [ E(α_d) ∧ E(α_e) ] ⊗ B_(α^d) A_(α^e)(Π560_source X).

The initial Π560_source is the split 1408→560 projector at this p. Both pair orders are summed in this formula; no additional symmetrizing factor is implicit. The projectors, contractions, and marked E all intertwine Spin(10); hence so does F4. It preserves the sign of Γ(p)/(2c) on the geometric spinor factors, because each projector has two Clifford operations and the contractions do not act on spin labels. Its values at the two marked chiralities belong to separately normalized native centered vacuum anchors, as in [the preceding center mark](../p05_117_spinor1408_degree2_20261209/center-mark.md).

The denominator set is admissible at 65521: the checked pair map has denominators dividing 8, the marked metric has entries ±1 and +4, and the projector denominators are 8, 10, and 144. Thus an exact modular nonzero coefficient proves that this declared rational tensor is not identically zero. The [Rust control](check.rs) specializes c to 41224 and tests the chirality projection of Π560 of the single bivector e1∧e3 times λ15. At native creator mask 15 the output on each chirality is nonzero, contains 90 signed geometric entries and has lex-first key (0,1,11) coefficient 7337. The checker validates gamma trace and chirality of those outputs. This is not a physical evaluation, and the certificate does not say that the two output tensors, or their eventual physical coefficients, are equal.

## Expense and limits

One native creator pair has at most 120 mask choices; a general four-creator bank has at most 1820. The j4 construction requires only the same 3-form table and fixed geometric projectors, not a new highest-space solve. In the normalized Clifford-word implementation a four-creator word on a true vacuum can be applied as (2c)^4 times the antisymmetrized active Clifford word, without expanding independent radial-mask branches. This is a candidate costing rule, not a benchmark or an authorization to read new rows. Actual support inflation and usable rank gains depend on the full signed template at the selected v* and its lifted compact 128/432 transport, center and deck normalization, and raw row qualification. Independence from j2 as a split and descended Hom block follows from the grading; independence of specific pole observations does not.

## Reproduction

Compile check.rs with rustc --edition=2021 -O -C overflow-checks=yes. Its first argument is SQPGATE1 device.json.bin SHA-256 330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b. Its second is the [exact pair120 TSV](../p05_117_remaining_D7_source_20261209/held-out-test/reduction/pair120/pair-exact-and-modular.tsv) SHA-256 3d7e83cc25f394b3e33adcfdac886d24ebb6a8009b83c11d2661d4fadb10e24a. Compare standard output with [check.log](check.log).

## Full modular transport handoff

Append the argument full to emit [native-j4-template-mod65521.tsv](native-j4-template-mod65521.tsv) and the [cost log](full.log). It evaluates the preceding fixed formula on Hε = P560,ε(v*) without resetting its scale, and independently matches all twelve nonzero ambient Hε coefficients against the j2 source. Output columns are chirality, compact_dim, creator_mask, a, b, spin, coefficient_mod_65521. The bivector indices and spin labels are exactly the normalized j2 conventions. The compact split again uses the n-contraction 128 section and its transverse-only 432 complement.

There are 4,095 contributing ordered distinct pair products per half, of at most 10,920 disjoint ordered products. The resulting table has 42,880 nonzero rows: for ε negative, 931 masks and 12,802/8,624 compact 128/432 rows; for ε positive, 928 masks and 12,842/8,612 rows. These are complete modular costs, not claims that any modular zero is a characteristic-zero structural zero. The exact rational lift is specified by the formulas above; the table is specialized for compatibility with the existing good-prime transport. The source is ready for future transport only. It does not authorize a physical job.
