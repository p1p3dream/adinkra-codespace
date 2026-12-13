# Signed HHH common quotient

This read-only Rust replay compares the archived legacy six-creator HHH representative to a newly reconstructed *HHH* abstract PBW right inverse. Neither v1 nor a native physical scalar is evaluated by the replay.

The comparison input is the same compact n∧X1∧X2∧X3. Lowering the split highest vector uses rt(-F4+2F5), rt=24297, followed by signed native creator and spin16 monomial conversion. The native comparison keeps the geometric two-leg coordinates in the ordered split leg frame, not in native Ward coordinates. The whole 25,400-coordinate result agrees at scale 64rt=48025 modulo 65521, including, but not limited to, the two formerly checked source pivots.

The right inverse is applied to HHH in the exact integer split parent and checked by T T^t on its image. The emitted 57,920 normalized native words are then independently evaluated by the signed T(W,b)=b·P_abs(W) using the native oldmap parent. All 25,400 merged coordinates equal the factored legacy six-creator image with the original degree-one parent attached. Unused or differing pre-Ward representative keys are not compared, since their differences can lie in ker T. Equality after T is the common-quotient certificate. It is a finite-field calibration of native source coordinates, not a claim that all expressions were compared over characteristic zero; the archived integer HHH identity and the integral right-inverse reconstruction are separate exact arrows.

Both HHH representations use the same archived signed odd half-trace, not two independent choices. The exact signed conjugation transcript verifies the per-letter minus and eight-letter cancellation and binds S h = -σh through the already calibrated HHH physical branch. Thus applying (h+σh)/2 to the common source preserves the agreement and must not introduce a second 1/2. The archived unprojected anti-trace is not asserted zero. The external ell +1/4 and negative geometric-center convention remain in the physical route once.

Pure physical anchors do exist after projection at retained indices 0 through 3: 38603, 60649, 43681, 58027. The receipt collection d19d9688… binds route12 choice 2 and pure signed ell order -2, and the replay checks individual receipt digests, pass coverage and modular sums. They fix the physical normalization of the matched HHH line; 60095 is a mixed scalar and is not used. The abstract multiplier 48025 and these physical ell responses are different objects. No further scale is inferred from a mixed receipt or from a pre-parent. A standalone native terminal evaluation using the PBW route was not executed; it is not needed to re-fix this HHH source normalization when the same authenticated selected physical map is used downstream.

## Replay

Use a private scratch directory. Copy Cargo.toml, Cargo.lock and src from here, and the six JSON files under evidence other than source-common-audit.json. Unpack checked-letters.tsv, hhh.out, lhh.out, exact-120-parent-1-65521.tsv and literal-root-controls.tsv from the signed native conjugation archive. Copy tables.json, abstract-stencil-container.json and oldmap-120.json.gz using the pinned digests and locations in ../raw7-compatibility/README.md.

Run:

    cargo run --offline --release --bin hhh_inverse > HHH-inverse-native.tsv
    cargo run --offline --release --bin common

Decompress the provided canonical HHH-inverse-native and common-tensor-native payloads to compare byte-for-byte. Receipt elapsed time varies; source/body digests, counts and anchored physical values are deterministic. The factored full-domain legacy source reconstruction took about 26 s locally, ~415M moves in total, partitioned at 250K moves per guarded chunk. The T application used 446,216 applications, at most 15 per packet row. Neither step uses raw physical site rows, seed coefficients or a terminal driver.
