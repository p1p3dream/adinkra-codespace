# Independent finite-field aggregate

This verifier reads only the full seven-branch stencil and compressed exact lambda Taylor TSV; it does not read the root aggregate, request plan, or raw physical seed. It consumes every one of the 20,855 axis-specific Taylor rows once in the coverage set, rejects duplicate input keys, and checks equality of axis-independent base evaluations at duplicate addresses. It uses 44 distinct base addresses for the pure-lambda offset. Denominators must be units modulo 65521.

The down/down branches read F1 at (x,y)=(0,0),(1,0),(2,0) as stored Taylor exponents. The F0 mixed branches read (0,0),(0,1),(1,0),(1,1), with signs +,−,+,− respectively because the geometric y is −εδ. Theta-only stored branches already include the Taylor half. For the pure lambda symmetrized ordered branch the Taylor coefficient omits same-slot composition. The missing term is −2α F0 at each axis, from (HJ+JH)/2=−αI/2 on four commuting lambda slots. Axis weight −2/(9α) then adds +4 times the base constant. The alternative route, correcting just the theta same-slot contraction and keeping the full Euler channel separately, gives the same scalar correction. The sums use true α=1,−2,+2 and the preceding exact metric audit.

Modulo 65521 the seven weighted branches give [48111,22911,8318,59968,7245,33640,16375]. Offset +4, F0 part 51711, F1 part 13819. Native z=+δ gives 9. Mutations: z=−δ gives 37892; missing offset gives 5; flipping both pure/mixed lambda-up signs gives 18290. These are trace coefficients of the specified join, not a full matrix or an independent physical read.

Run cargo build --offline --release, then target/release/tracejet-active STENCIL_JSON VALUES_TSV. Inputs pinned in INPUT-SHA256SUMS.
