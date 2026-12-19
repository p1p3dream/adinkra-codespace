# Compact 432 transport from the calibrated 560 vacuum highest

Use the normalized coefficient gamma frame of the [degree-two source](../p05_117_spinor1408_degree2_20261209/README.md): (p=a_1-2a_6), (n=a_1+2a_6), and (E) the nine compact slots. The generator here is
[
L(a,b)v=langle a,vangle b-langle b,vangle a,
qquad L(a,b)_{m spin}=[Gamma(b),Gamma(a)]/4 .
]
Use geometric action, not an unconverted pullback or transpose. The orthogonal native (e_9) is exactly (n), rather than a unit rescaling of (n); (a_3=e_3+e_4).

Let (H_\epsilon=P_{560,\epsilon}(v_*)) be the previously logged unrescaled compact highest, with eigenvalue (epsilon) under (Gamma(p)/(2c)), (c^2=-1). On each chirality the compact highest (Gamma(p))-eigenspinor in this label convention is (s_{15}-\epsilon c s_{31}). The exact rational real/imaginary calculation gives
[
U_\epsilon=(a_2\wedge a_3)(s_{15}-\epsilon c s_{31}),\qquad
L(a_3,n)H_\epsilon=U_\epsilon/4,\quad L(a_2,n)H_\epsilon=0 .
]
Both halves pass the four compact raising tests and doubled Cartan weight ((3,3,1,1)) on (U_\epsilon). Its gamma trace and contractions with both (n) and (p) vanish. By contrast
[
\iota_n H_\epsilon=(7/32)a_2(s_{15}-\epsilon c s_{31}),\qquad
\iota_n L(a_8,n)U_\epsilon=-4a_2(s_{15}-\epsilon c s_{31}).
]
Thus in the reverse derivative the compact-128 projection is (-128H_\epsilon/7); do not discard its compact-432 remainder. The exact compact-128 section on the (n)-contraction is (n\wedge u/4-\gamma_E\wedge\Gamma(n)u/28). The replay checks all nine noncompact directions on both real/imaginary components against that section.

## Sparse matrix and how to consume it

`grade2-transport.tsv` (SHA-256 112dfb2600e75db943343d1b0dbf190ca5cc13c04e6bc00e48357e51be98a8bf) takes the signed pair coefficients in the pinned degree-two template. Each row is `epsilon, pair_mask, w, derivative, coefficient_mod_65521`, tab-separated. Multiply by the incoming weight of its exact `(epsilon,pair_mask)`, then sum. With
[
A_\epsilon(w)=\frac{1+\epsilon c Z}{2}\,P_0(w\otimes\mathrm{seed}),
]
derivative −1 means (A_\epsilon(w)); derivative 0 through 8 means (L(e_a,n) A_\epsilon(w)), with the compact slot (w) inserted before the derivative. The two epsilon rails are distinct and must not be averaged. The center sign is the separately qualified geometric convention (Z=-\Gamma(p)/2), so the (epsilon=+) rail uses (1+cZ). Center commutes with this stabilizer derivative; apply the projection only once. The output includes no outside coefficient for its eventual scalar observable. It has 120 signed pair routes and 2392 merged terms, all nonzero: per chirality 84 identity and 1112 single-derivative terms.

The implementation does not run a degree-two tensor constructor. It transports the already qualified template by simultaneous compact row reduction. The single-derivative highest equality above describes the actual geometric quotient. For compiling in the larger **formal** (9\otimes128) derivative module, use the equivalent pure highest
[
2\{L(a_3,n)A_\epsilon(128)+L(a_2,n)A_\epsilon(F128)\},
\qquad F=L(a_3,a_7).
]
The second term follows by commuting (F) through (L(a_2,n)H_\epsilon=0). Keeping both terms in the formal module before taking compact descendants avoids extraneous highest components. The compiler checks every dependent compact relation from the 36 operators against the symbolic action, not merely equality at one highest slot. It binds the actual left Clifford Fock phase on mask 128. Both chirality-specific compact orbits have finite-field ranks 128 and 432, with exact highest-weight and Weyl upper bounds; the emitted table is over 65521. No seed array, Ward target, terminal coefficient, or new physical datum is read.

## Replay

From repository root, with a fresh scratch build:

```sh
D=docs/11d-offshell-work/P05/p05_117_spinor1408_vacuum_transport_20261209
G=results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin
T=docs/11d-offshell-work/P05/p05_117_spinor1408_degree2_20261209/native-pair-template.tsv
test "$(shasum -a256 "$G" | cut -d' ' -f1)" = 330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b
test "$(shasum -a256 "$T" | cut -d' ' -f1)" = a74eebb82e14bbdba4d23332699458027aff6e0449c1a43d1a4eecff5b0175f5
X=$(mktemp -d)
rustc --edition=2024 -O "$D/transport.rs" -o "$X/transport"
"$X/transport" "$G" "$T" "$X/matrix.tsv" > "$X/transport.log" 2>&1
cmp "$D/grade2-transport.tsv" "$X/matrix.tsv"
cmp "$D/transport.log" "$X/transport.log"
```

## Independent source-only degree-two stencil audit

The release Rust checker in `src/main.rs` independently forms the creator weight as ((2c)^2(\gamma_i\gamma_j-\gamma_j\gamma_i)/2), including the diagonal conjugate-pair case, evaluates the two native Clifford letters, and attaches the pre-charge odd unit sign. It forms the one-letter Ward row with its two grade contributions and no open degree-one (j) label, accumulates the straight rail, and only then attaches its signed center mate once. Equal terms cancel before hashing. Each zero-free sorted binary row is six bytes, `[r,t,u,w,lo(residue),hi(residue)]`. No seed parameter or native-reader code is present.

```sh
TABLES=/private/tmp/p05-d7-u84.EtB2JDpx/tables.json
X=$(mktemp -d)
cargo run --offline --release --manifest-path "$D/Cargo.toml" --bin p05-1408-source-stencil-audit -- \
  "$TABLES" "$D/grade2-transport.tsv" "$D/first-four-sites.tsv" "$X/exports"
```

The optional triples file can contain up to 40 distinct (r,t,u) rows in order, with (r=1) or 3. If omitted, the checker hashes the two prescribed (r=3) controls. The optional output directory must not exist. It receives one `r-t-u-{minus,plus}.bin` per requested pair. The independent first-four run matched every leaf count and hash in the archived batch receipt, as recorded in `source-stencil-control.json`: 1486, 1942, 616 and 938 leaves on each respective rail. Elapsed time is diagnostic and not part of the binary stencil hashes.

## Eight-map import and replay

The geometry export schema is `{maps:[{map_id,pairs:[{pair_mask,epsilon,entries:[[a,b,spin,"real_num","c_num","denominator"],...]}]}]}`. Here (a,b) are the normalized SQPGATE1 slots in increasing order, (epsilon) is the eigenvalue of (Gamma(p)/(2c)), and increasing bits in `pair_mask` are the creator order. Exactly eight distinct map IDs are required in actual mode. Coefficients are interpreted as ((real+c\,imag)/denominator), with (c=41224mod 65521). Decimal strings are reduced without machine-size numerator limits. Nonunit denominators, duplicate IDs or pair/coordinate keys, invalid masks and out-of-frame labels are rejected.

The generalized compiler does not accept a compact split as a premise. On every nonzero pair it checks the full gamma trace, (p)-contraction and sheet relation, then constructs the 128 projection by the (n)-contraction and checked section above. Its difference is the 432 part. Both are expanded using the same calibrated signed anchors, and the projected native actions are merged only within `(map_id,epsilon,pair_mask,w,derivative)`. The resulting map IDs are preserved through the source-only Ward/center leaf verifier. These are finite-field coefficient templates, not pole values.

Replay, after verifying the incoming export against its independent seal:

```sh
D=docs/11d-offshell-work/P05/p05_117_spinor1408_vacuum_transport_20261209
G=results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin
X=$(mktemp -d)
export CARGO_TARGET_DIR="$X/target"
cargo build --offline --release --manifest-path "$D/Cargo.toml" --bins
rustc --edition=2024 -O "$D/transport.rs" -o "$X/transport"
"$X/target/release/hom_input" SEALED_NATIVE_GEOMETRY_JSON > "$X/hom-geometry-mod.tsv"
"$X/transport" "$G" "$X/hom-geometry-mod.tsv" "$X/hom-transport.tsv"
SHA=$(shasum -a256 "$X/hom-transport.tsv" | cut -d' ' -f1)
"$X/target/release/p05-1408-source-stencil-audit" \
  /private/tmp/p05-d7-u84.EtB2JDpx/tables.json "$X/hom-transport.tsv" \
  "$D/first-four-sites.tsv" "$X/hom-leaves" "$SHA" > "$X/hom-leaf-receipt.json"
```

Control: removing the split tags from the legacy 144 geometry fixture, then applying the generalized importer and projection, reproduces all 2392 older records byte-for-byte after removing the new control ID. An eight-ID replication of that known fixture independently reproduces all 64 legacy rail hashes over the four archived controls; it is a routing regression, not an eight-dimensional independence test.

### Sealed actual eight-map output

The authenticated `../p05_117_spinor1408_hom_frame_20261209/vstar-native-eight.json` has SHA-256 `6f96e2a158e7cdfefe27b87eaf4e34053cc92809befadadab2cc938558bb8b78`. Its geometry carries the common 560 factor and detector-normalized probe already. The output `j2-eight-transport.tsv` (7d39bc00a5964ef6e429128ca7d00cc975bfa10d27098502170c79384390f6e7) contains 9993 terms across the eight live maps. Their sparse native geometry column rank is eight modulo 65521; this does not certify independence on physical rows. The ordered IDs are `g0-s144-k0`, `g0-s144-k1`, `g0-s560-k0`, `g0-s560-k1` followed by the same four `g1-` IDs. g0 and g1 use the plus and minus center, respectively.

For original, unresidualized source lists on all 18 retained triples, replay with `../p05_117_spinor1408_vacuum_20261209/sites.tsv` (87fea959a10b84ee7462b66440b7cf49c3b4f18ec7cd7c5faf20390dd4eb39ec) instead of the first-four fixture. `j2-eight-leaves18.json` (0c519808e5eed7493b3d84237a029bf6868842585da5337ff8f54e7adef16392) identifies all 288 signed files. The 144 populated rails contain 219680 terms, and the 144 opposite rails are empty. Their exact binary format is the six-byte format above; `j2-eight-leaves18.SHA256SUMS` is directly checkable from an export parent with its list directory named `leaves18`. Neither the geometry transport nor these source lists used the seed.

## Two degree-four source rails

The [degree-four recipe](../p05_117_spinor1408_higher_grade_preflight_20261209/README.md) is equivariant and preserves the geometric chirality (epsilon). Restricting its source to either 560 chirality gives separately marked maps `j4-minus` and `j4-plus` on the fixed creator sheet. Their source archive supplies a nonzero exact reduction on each restriction. At the detector probe, each retains its centered anchor (A_\epsilon), and their transported matrix has rank two over 65521 with no dependency across the separately marked sheets. This is a source certification. It does not assert independence of the physical observations or add separate j12 directions under deck descent.

For grade four the Ward leaf audit constructs the creator coefficient as
[
(2c)^4 \,\frac{1}{24}\sum_{\sigma\in S_4}\operatorname{sgn}(\sigma)
\gamma_{i_{\sigma(1)}}\gamma_{i_{\sigma(2)}}\gamma_{i_{\sigma(3)}}\gamma_{i_{\sigma(4)}} ,
]
directly enumerating all permutations with literal Clifford occupation rules. It separately specializes the same algorithm to degree two and checks all (120\times256=30{,}720) word/mask cases against the preceding pair convention. The original eight-map j2 replay under this implementation still produced the same 288 signed file hashes and counts. Both grades keep the pre-charge odd sign, one positive Ward derivative with no open j label, and the center half factor applied exactly once.

Use `hom_input .../native-j4-template-mod65521.tsv --j4` instead of the JSON input in the eight-map replay. The file is pinned internally at SHA-256 412decc9863ac4e8417b06499d0ed0aa7b97767b07c72b59ba4659b9a777db0f. There is no added physical normalization or coefficient scale. Use the same fixed `sites.tsv` with 18 rows for the original leaf lists. The signed transport is `j4-two-transport.tsv` (3712287cbfd0423e9625691c7b7e08d413f78bb3ad529969dc7858a84f985f91). The 72 original binary leaf files are specified in `j4-two-leaves18.json` (dc81b93ca335da225a25ccee667648baa2d5ee6aaade3fbebc7dfffbf3b23029), with checksums in `j4-two-leaves18.SHA256SUMS` (01755ac73ee810f6d98e285eba7b7a840f596974164aad6373d3236ee501fe38). Each map populates only its matching rail, for 69,038 minus and 69,084 plus leaves over the panel. No seed was opened.

## Direct creator-commutator and imported j2 charge bridge audit

`src/bin/pair_commutator.rs` decodes the exact raw signed gamma blocks and reconstructs the 45 physical label generators (A_{ab}=\Gamma_b\Gamma_a/2) in the orthogonal ten-vector stabilizer frame, with (e_9=n) of norm 4. Every generator equals the literal rational root archive. At the fixed reference, the actual left Clifford generators have anticommutator (2h_i\delta_{j,\bar i}), where (ar i) reverses labels within the same half. Form the actual quadratic lift (J=\frac14\sum_{j,i} A_{ji}h_i Q_jQ_{\bar i}). The commutator is calculated by
[
[Q_jQ_{\bar i},Q_s]=Q_j\{Q_{\bar i},Q_s\}-\{Q_j,Q_s\}Q_{\bar i}.
]
All 720 literal creator columns (C_s=Q_s+cQ_{s+16}) preserve this graph and produce their direct action. Against these commutators the archived (E:\Lambda^3W\to\Lambda^2 C) satisfies all 5400 generator-column equivariance checks **over Q(c)**, clearing the known small denominators. Thus constructing higher exterior degrees by applying this *direct 120 map* to vector triples and then wedging its native output is equivariant. It does not require that this 120 isomorphism itself be the exterior square of a 16-space map, a statement that would not even match its domain.

A separate check reads all old composed even abstract charge-pair coefficients from the pinned Hom frame, reconstructs the matching split vector columns and abstract even-spin gamma action, and checks all 5400 composite identities **exactly over Q(c)**. Clearing 16 in the generator and 64 in the old composite suffices; all stored residues are checked by reducing the exact coefficients. This quantitatively distinguishes a valid `Λ²(even)→Λ³W→Λ²(actual)` intertwiner from an invalid attempt to extend it by exterior powers of a degree-one map. The two chiral degree-one representations need not be equivalent, while their exterior squares are both the 120. The old composite was used only at degree two. The independent full j4 export uses the actually calibrated degree-one native sheet instead. `pair-commutator-audit.json` (8ecf78c723d00158a9fc5b3413fa96efea898456e2f9094cd268dd6388b987ca) contains both exact checks.

Replay from repository root:

```sh
P=docs/11d-offshell-work/P05
D="$P/p05_117_spinor1408_vacuum_transport_20261209"
E="$P/p05_117_remaining_D7_source_20261209/held-out-test/reduction/pair120"
G=results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin
cargo run --offline --release --manifest-path "$D/Cargo.toml" --bin pair_commutator -- \
  "$G" "$E/literal-root-controls.tsv" "$E/pair-exact-and-modular.tsv" \
  "$P/p05_117_spinor1408_hom_frame_20261209/frame.json"
```

## Full thirteen-map j4 and degree-six recurrence

The signed degree-one j4 export is `../p05_117_spinor1408_hom4_frame_20261209/vstar-native-thirteen.json` (2a1929cb157ecc68f9ad600aa81d1c7efbb2a7b4de2a487a04187bcced20d49e). Run `hom_input INPUT --hom4` followed by the usual native transport. The 187011-term result (0ad69a1c8c2f59ae07b849274f347c37993a218b82ebb12ebb60f26a0f32ef37) has rank 13 on source geometry, not physical rows. The two unresidualized manifests `j4-thirteen-leaves18.json` and `j4-thirteen-leaves24.json` bind the original 18-site and distinct 24-site panels separately; the corresponding checksum lists bind all 1092 populated/empty rail files. The two manual j4 maps are separate controls and are not appended to the 13.

For degree six and eight the independent creator evaluator uses the memoized exterior recursion (A_I=\sum_i (-1)^{pos(i)} \gamma_i A_{I\setminus i}/|I|), memoized on literal subset and starting Fock mask. The intermediate mask is fixed by the folded subset; every integer antisymmetry division is checked for exactness. The multiplier ((2c)^{|I|}) is applied once. `--creator-check` compares with every old j2/j4 word at every active mask (30720 and 465920 cases) and checks nonzero and zero controls in both new degrees. It does not enumerate (6!) or (8!) permutations.

The actual direct-E j6 packet imports via `hom_input INPUT --j6 AUTHENTICATED_SHA`. Keep source IDs and center by **geometric chirality**, opposite source chirality. The signed source matrix (cca4bc3b5096339cd77ce7e289300304962f519ec57805a68186aed2085cdabb) contains 117095 terms across two maps, rank two over the native geometry field. The original leaves `j6-two-leaves18.json` (a9bf6f90f548f2b7ef1727b6cfa59d62601ab661fe473b394053b485f0420046) have 155644 terms across 36 populated rails and 36 empty opposite rails. The result does not itself read a pole. No part of these checks reads a seed or evaluates a physical row.

## Full twelve-map j6 and five-map middle j8 panels

For j6 use `hom_input INPUT --hom6 AUTHENTICATED_SHA` with `../p05_117_spinor1408_hom4_frame_20261209/vstar-native-twelve-j6.json` (b03b33eceaa9f4690fc224d536a77a43d620a64be02cccb57d8d67390c69f1d5). The input is the producer's unit-minor DVR specialization: its stored residues are not relabeled as characteristic-zero rational coordinates. The transported 678218-term matrix (a49113dc649bbddec821f1cb75b580aa858106f5a7d6beb313bf0b1b142a369b) has rank 12 in native source geometry. `j6-twelve-leaves{18,24}.json` and their matching checksum lists bind the original panels, respectively 927522 and 1300642 populated-rail terms.

For j8 use `hom_input INPUT --hom8 AUTHENTICATED_SHA`. The merged input is the ordered JSON maps from `../p05_117_spinor1408_middle_frame_20261209/certificates/0-560.json` (c93cd79de1b2dc9fa9025e85d224b33d1ab04fef0df7aa37198afd24adfa4efe) then `0-144.json` (7905b2f40a761711751ff4d8201c20bdfe6b423b914837ce660dc264d4610891), with prime 65521 at top level. Compact JSON serialization with `jq -c -s '{prime:65521,maps:(.[0].maps+.[1].maps)}'` produces 7027897969974fce00bd0d167c908379b2713313dabee10e28895f473a3c8256. This binds a five-map chosen midpoint half, not further independent conjugate mates. The transported 439218-term matrix (8c32a429b45ed0ac3e2fef827356a7e6aafd3e040f525e1911f8872c92eacfbd) has rank five in native source geometry. All rows are on the already specified odd raw v* read and get no extra deck half. `j8-five-leaves{18,24}.json` and checksums bind the original panels, respectively 385266 and 538698 populated plus-rail terms. Matched pole ranks still require independent typed physical contraction; these stages have zero seed reads.

## Non-full mask vacuum weights and fallback palette

For a literal top read `(r,t,u,m)` with dual exterior mask m, a creator mask I changes the left active output from `tp=t XOR fold(I)` to t. Its exterior Clifford weight is evaluated at tp, before applying the vacuum ratio. Here `fold(m)=low8(m) XOR reverse(high8(m))`. In the corresponding (P_0) vacuum sector, the coefficient at ((tp,m)) is its coefficient at ((s_0,0)) times
[
  \lambda(tp,u,m),\qquad s_0=tp\mathbin{\mathrm{XOR}}\mathrm{fold}(m).
]
Use (s_0), not (tp), in the native Ward and center leaf. The compiler multiplies the creator weight and the ratio exactly once and then uses the existing centered Ward path. The previously pinned full-mask shortcut is the special case (lambda(tp,u,65535)=(-1)^{|tp|}). The empty-mask ratio is one.

The exact recurrence in `src/vacuum_factor.rs` comes from the annihilator (Q_p^{\rm rad}-c\gamma_p): at (N=m\setminus\{k\}) with (k\in m, p=15-k), solve its coefficient equation for the contraction from ((tp,m)). Its other two terms are the active (gamma_p) contribution on ((tp\mathbin{\mathrm{XOR}}2^{\min(p,k)},N)) and, when (p\in N), the exterior multiplication contribution from ((tp,N\setminus\{p\})). The shrink is strict and preserves the base sector (s_0). All signs are from the literal Clifford anticommutator and Koszul order. The ratio does not assume an arbitrary theta coefficient equals the full-mask unit sign. `nonfull_control` verifies the result by synthetic (P_0) number-polynomial projection on two sectors of opposite right parity, all 131072 mask coefficients, then 252 direct ordered creator comparisons taking target coefficient positions after literal multiplication. No seed is used.

For genuine necessary rows at (v_*), require (d=16-|m|+r\in\{1,3\}), odd total theta parity (|t|+|u|+|m|), and weight
[
\mathrm{wt}(128)-\mathrm{wt}(t)-\mathrm{wt}(u)-\sum_{b\in m}H_b
]
in the pinned grade-(r) active chart weight set. (H_b) is the literal radical Cartan label from the rational compact rotation matrices; the exterior trace shift is zero. `nonfull_sites` recomputes all four axes and rechecks all 18 full-mask gate controls. Its stage receipt `nonfull-sites.json` describes a bounded candidate palette. `nonfull-frozen-sites.tsv` uses only eight selected non-full positions for the two fixed residual directions. `nonfull-frozen-source.json` and its checksum list bind the resulting 82832 original signed source leaves of the frozen combinations. A cheap (d=3) coordinate is ((1,114,137,64383)), independent in address from all full masks; a cheap (d=1) coordinate is ((0,156,102,65503)). Their prices concern stencils, not physical independence. These fallback rows were not physically read here.

Replay `nonfull_sites TABLES E120/literal-root-controls.tsv VAC/sites.tsv` for the gate and `nonfull_control` for the literal synthetic checks. The source verifier accepts a fourth field m in its site file, and the pinned frozen-two TSV digest selects the mixed-grade, two-direction input format. Input triple files default to m=65535.

## Two priority full-mask rows, original maps

The two literal full-mask positions in `full-two-original-sites.tsv` have no residual reweighting. The four `full-two-original-j*.json` manifests bind 22360 (j2), 79194 (j4), 80984 (j6), and 33670 (j8) original source leaves. Their combined checksum list `full-two-original.SHA256SUMS` resolves from the export parent with subfolders `j2,j4,j6,j8`. This source work checked all exported bytes but did not open the seed, contract these lists, or claim a physical determinant.
