# Grade-ten h12 and grade-fourteen h6 output-scope correction

The earlier all-input zero receipts for the grade-ten h12 A-only source projection and the grade-fourteen h6 geometric combination used an evaluator that retains only Fhat outputs of absolute charge six. A [systematic helper-scope audit](actual-image-curvature-fourform-charge-six-helper-scope-audit-v1.json) (SHA `3f6772b62a05e58dd607ec04da03d48e13c077c4bab70bffaddedc6fc652df7e`) checked all 49 direct call sites and two manual all-input replays. They do **not** establish full-output target identities. The original receipt files are preserved for provenance and explicitly superseded in their full-output interpretation by the [rejection sidecar](actual-image-curvature-fourform-grade10-h12-grade14-h6-projected-identity-supersession-v1.json) (SHA `f4ef617c2e58f60f7640856506c5f06f89c4929c225298c503ff049d6aad3deb`).

An unfiltered archived-PBW calculation on literal input `0` gives two nonzero full-output cells:

| Source combination | Output `2` | Output `32771` |
| --- | ---: | ---: |
| Grade-ten h12 A-only projection, integer source scale 11648 | `+2980454400000` | `-1362493440000` |
| Grade-fourteen h6 geometric `-q2+36q4-1584q6+192192q8` | `+1324646400` | `+605552640` |

Both outputs have absolute charge one. The [producer countercanary](actual-image-curvature-fourform-grade10-h12-a-only-full-output-countercanary-v1.json) (SHA `6c79f1a9ea7b65987444f7ea4a6a5d8c0c4d4eb1ca6e22260ed25fc686727d7d`) computes direct Clifford, right-Q, full PBW Fhat, and exact source-unit normalization. The grade-ten h12 row was [independently replayed](actual-image-curvature-fourform-grade10-h12-a-line-full-pbw-countercanary-independent-v1.json) (SHA `048239ab1386d4013370255e232b831fbd5450dc769f7f64a9196c39f8bec21b`). Its actual h12 split source is nonzero, with 4096 cells, [independently audited](actual-image-curvature-fourform-grade10-h12-a-line-split-jet-independent-audit-v1.json) (SHA `5fe18d90b57e362e142093d1a011f18d7a6df74e1e9a5b2a4e495e45b404f412`). The previous h12 all-input zero remains valid **only after charge-six projection**. The grade-fourteen unfiltered countercanary was also [independently replayed](actual-image-curvature-fourform-grade14-h6-full-pbw-countercanary-independent-v1.json) (SHA `6e1fb0c28baee6d1fcc96f6088ceaa88c73e8b3a3538d9900070beeabae89b7c`), with the same two nonzero outputs.

The A-only label means only h12-active source coordinates outside the six inherited channels vanish. The complete C-closed line also has nonzero first-h10 dressed-channel coordinates `8,9,24,33,36`; it is not a four-channel pure-geometric candidate. Its full h10 target quotient, complete h11 correction at h12, and physical selector compatibility remain open.

The separate grade-fourteen selected literal-row obstruction proof, including complete ambient correction screens and final homogeneous grade-fourteen strict regular-G4 exclusion, does not use the erroneous full-output identity as a necessary step and remains unaffected. No mixed-grade, pole, changed-parent, or off-shell conclusion follows from this correction.
