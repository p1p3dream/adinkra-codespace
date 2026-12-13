# Independent target functional for the fourteenth-column test

The exact rational certificate compares site [1,120,30,32703] with the thirteen retained functionals, in binding order. The admissible witness with coefficients (-2,1,1) evaluates to zero at all thirteen and to -128 at this site. This separates the target functionals, not the physical columns. It does not establish rank fourteen.

The Rust verifier shares the basic active Clifford representation with the search but constructs the radical terms independently, using antisymmetrized products and the three terms of exterior contraction. It checks the projector on the whole active basis, including its trace, idempotence and generator commutators; it evaluates all fourteen sites without reading a physical seed. The certificate, previous witness, site binding and gamma bank are digest-checked. To reproduce in a scratch copy of this directory:

    gzip -dc gamma.bin.gz > gamma.bin
    cargo run --locked --release --quiet > replay.json
    cmp replay.json witness-audit.json

The independent output digest is f0f3f54129cef57b242a694494e560974517e1c6a879419e64325e5721e75753.

## Two independent test positions

A second rational admissible witness from the archived graph family was reconstructed directly. Its evaluation and that of the first witness on the candidate and alternate positions give

    site [1,120,30,32703]:   -128     0
    site [1,180,30,49023]:     64  -768

Both columns vanish on all thirteen retained functionals. The 2×2 determinant is 98304 over the rationals (32783 mod 65521), hence the two test positions are jointly independent modulo the retained span. This is a statement about admissible targets only. Neither new physical column response was evaluated, and the selected physical rank bound is unchanged. In particular the second position is not authorized for a physical read by this certificate.

    cargo run --locked --release --bin independent_pair > replay-pair.json
    cmp replay-pair.json independent-pair.json
