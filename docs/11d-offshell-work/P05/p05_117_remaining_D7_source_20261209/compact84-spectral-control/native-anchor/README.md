# Native contracted compact84 anchor

This Rust replay exports the actual reference-chart theta-zero cochain coordinates of the contracted degree-one seed. It independently agrees with the adjacent spectral control byte-for-byte: lambda point support {0,7,24,31}, unit values, delta=1, c=41224, r=3, dual j=9, right mask u=36 and invariant tau=128, with 65,536 dense little-endian u16 entries and 6,561 nonzero. It first verifies the entire 256-term archived literal transpose covector ca624ad7 and its 52878 contraction. Four unit vacuum basis expansions also obey all sixteen forward dual annihilation equations with the normalized theta-zero coefficient.

The 13,178-row exported chart is the straight compact input mask 192 and the separately exposed center operand mask 63. Coordinates are (radical lambda degree r, dual label j, vacuum-left t, active-right u, compact input w), at that fixed lambda point. The lazy anchor function evaluates arbitrary w in the same point/grade convention from the pinned raw seed, not by treating unexported rows as zero. The reconstruction retains the vacuum frame as cochain data: the archive's row1 is a transposed extraction functional, not a cochain. The degree-one projection is pre-Casimir/pre-center and no ell factor is applied twice.

The Rust squarefree lambda-jet interpolation independently reproduces all 304 archived old120 coefficient rows, unfiltered, with no factorized vacuum commutations needed. Their corrected center operands are 45980 and 52364, giving 23655; the old unflipped radical grade would produce 55226 on the second operand and is rejected. The ordered-vacuum shortcut is not a replacement: even before the weight test it produces only 160 support rows, 26 of which disagree with the complete frozen row. For length three, the separate archived 210 highest root stencil reproduces all signed native keys and corrected 16788. This tests ordered cubic mechanics. A separate algebraic check covers all 36 old120 n-containing three-forms, the signed native generator insertion and reciprocal 7. It does not claim a standalone archived physical old120 n-leg residual or a v1 parent.

## Reproduce

Copy this crate to private scratch and provide the following pinned inputs (all byte digests are verified by the Rust source):

- From /private/tmp/p05-117-highest.dICxVc: D_eta-single117-equation.json.gz and descendant/active84.json.
- From its descendant/fullJ/degree1: vacuum-control.json and isolated-210-row.json.gz.
- From its descendant/fullJ/pilot120: isolated-120-row.json.gz.
- From /private/tmp/p05-117-degree3-shared.M1XONH: corrected-baseline.json.
- From /private/tmp/p05-casimir-rust.Sk1lqTY5: tables.json.
- From the signed conjugation archive two directories above: literal-root-controls.tsv.
- From the adjacent raw7-compatibility crate's ordered_dual replay: ordered-dual-coefficients.json.

Run cargo run --offline --release. Compare seed-receipt.json, ward-receipt.json and ordered-length-three-receipt.json with the evidence subdirectory. Compare known-control-vacuum-dense-le.bin byte-for-byte against the decompressed adjacent spectral reference.

No v1 site response, new physical probe, terminal evaluation, or site1401 interaction was performed.
