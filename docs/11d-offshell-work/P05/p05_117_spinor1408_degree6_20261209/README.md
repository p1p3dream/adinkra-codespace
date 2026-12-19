# A degree-six source with its two chiral markings

At the reference shell p=k−2ℓ, put W=p⊥. Use the fixed [degree-four source](../p05_117_spinor1408_higher_grade_preflight_20261209/README.md), with no change to its input normalization Hε=P560,ε(v*). Write F4(X)=Σ_I e_I⊗Y_I(X), with ordered four-creator masks I; the spinor chirality of Y_I is ε, the input chirality under Γ(p)/(2c). For the native pair map E of the [archived pair120 table](../p05_117_remaining_D7_source_20261209/held-out-test/reduction/pair120/README.md), let α_d be an exterior three-form basis of W and α^d its metric dual. Define

    F6(X) = Σ_(d,I) (E(α_d)∧e_I) ⊗ Π560(Γ(α^d) Y_I(X)).

Here Γ is the exterior Clifford product, which is the ordered product on mutually orthogonal distinct factors. The sign in the first factor is the permutation sign with **the new pair first** and the original four creators second, into increasing mask order. The projection is the same gamma-traceless bivector-spinor projector as before: Π560=1−J_W τ/8+J_W γ#γ τ/144. There is no average over triple order and no extra factorial. All operations intertwine Spin(10). Three transverse Clifford factors anticommute with Γ(p), while Π560 commutes, so the geometric output chirality is −ε. This flip is required: the degree-six creator factor has center eigenvalue c⁶=−1, and the full central eigenvalue must match the source. A third insertion preserving spinor chirality would not furnish this central channel.

The actual compact vacuum anchor to use for the geometric output is (1−ε cZ)P0(w128⊗seed)/2, opposite the degree-four anchor for the same source Hε. Its compact 432 transport uses the same marked mixed-generator convention. The exact tensor uses the already normalized pair table and fixed rational Clifford contractions. No new highest-space solve or physical calibration is assumed.

## Bounded good-prime witness and complete-template price

The Rust checker reconstructs the orthogonal W frame from the pinned Clifford table. It sums the 128/432 parts of the signed j4 input and returns every tested vector to the same ambient normalized coordinates as j2. It verifies both Clifford traces and chirality on each tested operand and output. It checks **native creator mask 63**, the ordered six-mask of indices 0 through 5:

| Source ε | Geometry ε | Nonzero ambient entries | Lex-first key (a,b,spin) | Residue mod 65521 | Compact rows 128/432 |
|---:|---:|---:|---|---:|---:|
| −1 | +1 | 12 | (0,7,1) | 27242 | 12/8 |
| +1 | −1 | 12 | (0,7,1) | 34368 | 12/8 |

All exact rational denominators are units at the declared prime and c→41224. The control therefore proves the rational source tensor is nonzero on each branch, not that any physical coefficient or pole observation is nonzero. The output grades j4 and j6 are different generic number eigenspaces, and their reflected partners j12 and j10 are distinct too. This gives independence as Hom directions after pairing, not an independence assertion about particular physical rows.

For a complete modular source bank, the exact number of disjoint candidate pair products and sparse Γ3/projector applications is:

| Source ε | Input four-masks | Compatible products | Sparse applications | Reachable six-masks before cancellation |
|---:|---:|---:|---:|---:|
| −1 | 931 | 61,446 | 491,568 | 7,361 |
| +1 | 928 | 61,248 | 489,984 | 7,355 |

These counts are exact for the admitted modular source support; final nonzero six-mask counts and compact transport expansion have not been measured. A complete bank should process independent six-mask buckets with a cached basis lift and reuse the compressed Clifford words. It was not built for this preflight.

## Reproduction

Compile check.rs with rustc --edition=2021 -O -C overflow-checks=yes. Give the pinned SQPGATE1 device, pair120 exact table, and the j4 native modular template as the three arguments. Their SHA-256s, respectively, are 330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b, 3d7e83cc25f394b3e33adcfdac886d24ebb6a8009b83c11d2661d4fadb10e24a, and 412decc9863ac4e8417b06499d0ed0aa7b97767b07c72b59ba4659b9a777db0f. Output and cost records are check.log and price.log. No seed is opened.

## Complete primary export

Append full after the three pinned paths to emit the complete primary source table and stage counts. Work is partitioned by final sorted six-mask; contributions inside a partition are merged deterministically before emission. The independent reversed mask-63 subset sweep uses an explicit adjacent-transposition parity check. The table columns are source_map_id, source_chirality, geometric_chirality, compact_dim, creator_mask, a, b, spin, coefficient_mod_65521. The IDs distinguish input branches; the center selector follows **geometric_chirality**. The a,b,spin coordinates and compact split are identical to j4. The file contains 157,876 nonzero coefficient rows: 2,987 masks and 46,036/30,460 compact rows for the negative-source branch, and 3,621 masks and 48,530/32,850 compact rows for the positive-source branch.

The Clifford ordering control in order.rs compares the recursive active sandwich against explicit alternating sums over all 4! and 6! permutations on every active Fock input mask, including examples with nonzero pair contractions. The recurrence uses the graded sign: inserting γ_i to the left of a k-form gives the next exterior lift by (γ_i A + (−1)^k A γ_i)/2. The raw creator word has the common (2c)^j factor on a unit vacuum and is not a naive ordered γ product. Of 1,536 exact tests, 1,024 differ from the unchecked ordered product. This test and the explicit creator-mask permutation check address different signs: Clifford contractions versus the ordering of native creator exterior labels.

## Support comparison

Regenerate j4 and then j6 from the exact pair coefficients, first at 65521 with the opposite root c=24297 (compile with --cfg root_minus), then independently at 65537 with c=256 (compile with --cfg second_prime). For each specialization, the j4 generator accepts full as the third argument; feed that output to the j6 generator in place of the admitted primary j4 TSV. The support checker compares the seven coefficient key fields and ignores values. Both reruns match all 157,876 primary coefficient keys exactly, with no missing or gained keys. Each has 87 negative-source-only masks, 721 positive-source-only masks, and 2,900 common masks. Hence the observed differences do not arise solely from cancellation at the primary split prime/root choice. Matches across these specializations are not a proof that every zero lifts to characteristic zero. The comparison exports were 2110165097c056a5fad08006973096dc9c4fdc1bb4051e468a4dc9b9fab4e04b (opposite root) and 96970ad5ccb5d7ee4e87c1b0b50a2c67828a4c4782c4464726bffe654976ad0a (second prime); see support.log.
