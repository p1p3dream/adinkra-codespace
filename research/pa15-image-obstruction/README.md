# PA15 degree-16 target-image obstruction

This isolated Rust crate computes a necessary target-image condition on the entire frozen PA15 span. It does not decide the summed degree-17 condition or the complete q2 system.

From the repository root:

```sh
cargo test --offline --manifest-path research/pa15-image-obstruction/Cargo.toml
cargo build --offline --release --manifest-path research/pa15-image-obstruction/Cargo.toml
research/pa15-image-obstruction/target/release/pa15-image-obstruction \
  /Users/brandon/code/adinkra-codespace-gpu-f-descent \
  results/pa15_restriction_v1/degree17_exact_kernel_candidate_v2.bin \
  results/pa15_restriction_v1/archives.tsv \
  /tmp/pa15-image-obstruction-fresh
```

The output directory must not already exist. Inputs are hash-bound. Checked exact integer arithmetic certifies the target inverse identity on all 1,760 basis vectors. Gaussian finite-field arithmetic replays factor runs and computes the image obstruction on candidate combinations. A nonzero archived gravitino response is a mandatory positive control.

The accepted report is `results/pa15_image_obstruction_rust_v2/report.json`. It retains the three rank-15 minors, matching determinants, duplicate-row mutations, source provenance, and positive-control results. Its characteristic-zero interpretation inherits the rational archive authority rather than reconstructing all original rational factors.

See `docs/adynkra-11d-pa15-degree16-image-obstruction-20260908.md` for the equation, proof, and exact scope.
