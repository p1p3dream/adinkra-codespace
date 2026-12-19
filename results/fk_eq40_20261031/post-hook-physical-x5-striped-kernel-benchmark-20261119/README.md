# Striped exact X5 leading contraction

The candidate replaces per-row modular CAS with 32 stripes of native unsigned
64-bit integer atomics. Each term is still reduced to the same three fields
before its addition. The host tracks a conservative cap on the number of
products before a device-side fold. For the largest modulus, p, pending
products are capped at floor(UINT64_MAX / (p - 1)) - 1, leaving room for the
previous field residue. All stripes for a row are within this aggregate cap.

`run-benchmark.sh` compares modes 0 and 2 using the same binary, device, word
range, source transcripts and batch sizes. It never writes to the production
output tree. `selftest.cu` compares against modes 0 and 1 at widths 1, 2 and 3.
The self-test forces a fold between two pushes, compares a repeated read, and
checks invalid-key rejection. The sanitizer transcript accompanies the source.

The replay is a test of one exact CUDA stage, not a CPU-versus-GPU or
full-program speed claim. Both ongoing production computations retain their
original binaries.
