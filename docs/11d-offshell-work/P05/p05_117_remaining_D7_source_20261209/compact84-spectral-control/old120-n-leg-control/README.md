# Old120: signed n-leg comparison at one frozen tuple

Two independent normalized paths into the same n-leg agree at the archived old120 output prefix (r,j,t,u)=(3,9,128,36), at delta=1. Both direct Fock1 recontractions give straight 42952 and corrected center 55239, hence (42952−41224·55239)/2 = 59146 modulo 65521. This is a nonzero compatibility control, not an ell pole or a v1 response.

The frozen old120 output Cartans and the archived lambda weights at grade 3 allow just one weight of the transverse two-form representation: (1,0,0,−1). From that weight, not from any measured result, select T=X1∧Y4 and fixed generator labels i=3 and 4 outside T. The two input linear combinations e_i∧T are expressed using the same literal compact84 orbit. Their different ordered, normalized expanded rows have 5,052 keys each. Each uses the direct Fock1 squarefree interpolation for J_i and J_i J_a J_a, and the corrected center pullback uses lambda grade 4−r exactly once. The factors eta_i are +1 and −1, respectively. Dropping the metric factor on path 4 would give 6375 rather than 59146.

The predeclared X1∧X2 control (roots 5 and 6) is preserved separately. It returned zero on both paths; the same archived weight check rules this weight out. This is a structural zero control, not a dependency test. There was no scan of output tuples and no new site or terminal run.

## Replay

Use the inputs and scratch setup from ../native-anchor/README.md. Also supply stencil-site7.json from the archived retained-site operator source, named abstract-stencil-container.json in scratch, SHA-256 019c693de9d892e0aea11a5d4892b94efd2d9b0ebb10f0db2ebbefdd6339aa47. Only its immutable abstract compact active-spin orbit is used here. Copy this crate to private scratch and run cargo run --offline --release. Compare signed-n-leg-control.json to the evidence. To replay the zero control instead, copy evidence/nleg-zero-source.txt over src/nleg.rs in a separate scratch copy and compare the emitted signed-n-leg-control.json to the structural-zero evidence. This new package does not replace the native-anchor source or its receipts.

The two compressed expanded rows are named by their uncompressed receipt SHA-256. Each is a JSON object mapping decimal packed native keys to residues, with key encoding r<<28 | j<<24 | t<<16 | u<<8 | w. Decompress and check the exact uncompressed filename digest and the 5,052-entry count before independent seed recontraction.
