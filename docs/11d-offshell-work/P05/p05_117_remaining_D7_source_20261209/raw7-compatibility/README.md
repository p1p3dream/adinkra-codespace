# Column 15: raw7 and signed packet compatibility

No candidate or retained-site v1 response was evaluated. This archive qualifies the seven-creator input convention and the abstract packet join. It does not provide a native K/I parent, Ward output, terminal residue, or rank increment.

## Replay

The archive uses the 65521 reference chart. In a fresh scratch directory, copy Cargo.toml, Cargo.lock, retained-engine.rs and src from here. Copy `../column15-reduction/raw7-inventory.tsv` into that directory. Extract `compact-word.out` from `../signed-native-conjugation.tar.gz`, whose SHA-256 is `dba161f7e8263b59b6ced3aaa9a19ebc0dcedbaa56229ac37318654ebb7507a3`. Supply `oldmap-120.json.gz` from the archived D5 basis `/private/tmp/p05-117-D5-basis.f1vlJW6t`, SHA-256 `b1a95d28c270ed53b24aab91c130108695a2582c1e13a401c55454a153469aaf`. The inventory records the complete raw7 paths and their digests. Each raw bank has a companion JSON completion record checked by the replay. To relocate these archives, change just the inventory paths to the new absolute paths. The evidence contains the paths used here.

From that scratch directory:

```sh
cargo run --offline --release --bin p05-d7-raw7-adapter
cargo run --offline --release --bin section_plan
```

The first replay checks all archive digests, completion metadata, coordinates and mask coverage. It recomputes only two archived site-0 word controls, one nonzero and one exact zero, and never contracts a packet against a site's raw7 bank. It checks the creator/dual ordering with synthetic CAR controls, exact split-leg wedge signs with explicit minors, and the +1/2 odd half-trace convention with signed samples. The original signed 32-letter conjugation transcript also replayed byte-for-byte; that transcript is independently reproducible from the conjugation archive. The two abstract join schedules produce the same 23,384-coordinate `abstract-dual-contraction.json` with SHA-256 `e1dc5baad290b3bd2870f128a653e498d167295b2b65741dd92cf3edd3ba3876`. Its coordinates are creator mask, geometric two-leg mask, geometric spin16 label and residue. Do not relabel its last two indices as native Ward indices.

The section-plan replay works wholly in the abstract geometry. Over 65521, the 1920 nonempty parent components are indexed by native three-form mask and dual charge index. Their span has rank 560. It selects 560 independent old-parent components and verifies that every v1 geometric row lies in their span. The v1 rows span a 496-dimensional subspace at this prime. This does not assume that modular rank 496 is the characteristic-zero rank.

## Missing physical tensor and bounded extraction plan

The physical archives give an actual degree-one old120 projector and signed checks, but not an exported reusable map on the charge-contracted geometric 560. The abstract right inverse in the packet compiler acts on abstract two-leg/spin16 coordinates; it cannot supply that physical map. The old source parents from HHH or LHH are already specialized contractions, so their stored values do not substitute for the missing linear tensor.

Let `T(W,j)` be the checked coefficient of creator j in the abstract old120(W). The missing physical data are the literal, selected-parent rows
`B_j P120(W)` in the same reference-norm vacuum convention, for the independent `(W,j)` list in section-plan.json, or an exact supported extraction of their linear combinations spanning the 496-dimensional modular v1 subspace. The output must preserve the native ordered Ward word and all physical vacuum/coefficient indices. A bare scalar evaluation is not a lift. Neither an arbitrary abstract-to-native spin label map nor a separate fit on each selected test row is sufficient.

A finite supported route is to recover the selected degree-one parent from its archived compact-highest seed and projector `P120=(35-C_total)/14`, using the old120 negative geometric center and its descent. Extend the three-form argument by exact compact lowering and the archived one-letter noncompact rule for the n-leg part. Apply each dual to this operator, retaining both cross terms when commuting across a projected square: `[B,J^2]=[B,J]J+J[B,J]`. Check the dual action against the exact inverse-transpose charge representation and the same CAR convention used by raw7. Preserve the order when commuting a Ward operator through the seven creators; its exterior derivation acts on every creator position. The two terms with coincident contributions must be merged before dropping zero coefficients. This step is an algebraic extraction request, not permission for a physical read.

Before trusting the bridge for v1, regenerate an archived HHH same-tuple native parent key-for-key using the old known raw7 bank and all ordered commutator terms. Verify the odd half-trace without a second projection factor, then separately bind the physical ell +1/4 and negative center. An old scalar or agreement on an abstract source minor is not this control. No such geometry-to-physical tensor or validated bridge was found in the reviewed archives.

## Ordered dual constructor and one archived HHH gate

Run cargo run --offline --release --bin ordered_dual in scratch. In addition to the previously listed inputs, extract literal-root-controls.tsv from the signed conjugation archive. Supply tables.json from the archived native Rust Casimir controls (SHA-256 7bb4bb4a264597999a56524e0bb1ee63e213e92c7bf6c644717b80a4404363b1). Supply D7-2-price-10.json, D7-2-bank-10.json.gz and D7-2-parent-10.json.gz from /private/tmp/p05-117-twelve.0YGFvRWu. The audit output fixes their digests. No alternate site is a control.

The constructor restricts all 45 native Lie matrices to the archived charge half and emits the left Ward word and rightmost dual for each term of B_j P120. It retains both mixed terms in each square and the double commutator. Literal finite exterior replay checks 272 combinations and all 45 Lie slots on an ordered seven-creator word with four initial states. Separately it rebuilds the entire stored HHH parent on one prior tuple [1,1,254,61435]: 998 bank keys to 2,314 signed parent keys, with both Euler branches and the archived weight gate. Dropping the one-letter Ward operation fails this test. This native check starts with the old archived bank; it is not an end-to-end check of the new upstream v1 dual extraction.

The first missing literal input is the contracted degree-one compact seed B_j U84 in the same native vacuum frame for the needed dual labels, or the complete degree-one seed cochain U84 with its vacuum embedding from which these rows can be extracted. Applying a dual to the degree-zero vacuum would give zero and would not test the real anchor. The native HHH bank already eliminated these internal charge slots and cannot substitute for the missing input. No v1 or terminal calculation was attempted.

## Full upstream HHH golden from an archived raw7 bank

Run cargo run --offline --release --bin hhh_golden with the tables and old HHH fixtures listed above. Also supply raw7-10.json.gz from /private/tmp/p05-117-twelve.0YGFvRWu (SHA-256 e9d67c266b05d1861339252ae3b7b4386ccc287842951b2df5d04f062f95c0fd) and abstract-stencil-container.json (signed pair and compact-spin tables, SHA-256 019c693de9d892e0aea11a5d4892b94efd2d9b0ebb10f0db2ebbefdd6339aa47). Only the archived site [1,1,254,61435] is admitted.

This starts with 231 sparse entries from the complete archived 11,440-mask raw7 domain, not with the old 998 bank entries. It computes the three Hodge couplings from the signed metric and exterior ordering. The six-creator strip and an independent seven-creator/one-dual raw traversal agree on 42,575 outer terms. The latter inserts the degree-one identity sum(C_a B_a) on the right, with the creator insertion sign; omitting that sign fails the control. Two differently scheduled inner wedge complements agree on all 513 entries. The exact archived 998 native bank rows and all 2,314 parent rows match; those archived payloads are read only at the final equality checks.

These equalities are before the old120 Casimir/center projector and the external ell factor. The 2,314-key comparison follows only the earlier one-letter transport and Cartan gate. An alternative PBW right inverse may differ by a kernel element of the geometric realization. Identical raw bank keys are therefore not a required invariant unless equality of representatives in the chosen native presentation is established separately. Otherwise compare in the authenticated common selected quotient, or compare the exact projected effect with proof that the discarded difference is in the relevant kernel. Agreement on one scalar is not proof of global kernel membership.

Work is bounded per input raw row and per demanded complement, preserving the original 2M moves / 1M live / 210s caps. Local release replay took about 4.5 s. Demanded and independent inner arithmetic charged roughly 119.8M and 83.6M moves in total, not per block; measured maxima for those substeps were 6,386 and 2,160 moves respectively. No terminal seed visits. Receipt wall time is observational and need not match on replay; logical parent, counts and provenance hashes must match.

This is a full legacy HHH raw7 interface golden, not a comparison to the new abstract PBW geometry or a v1 value. No new physical probe was run.
