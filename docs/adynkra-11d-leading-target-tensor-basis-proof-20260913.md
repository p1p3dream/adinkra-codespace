# Complete constructive leading target-tensor basis

The 2031 covariant integral contraction graphs in the contract have degree
lambda^3 theta^4 and are linear in a vector-spinor input. Coefficients are
evaluated by vector-label pairing enumeration, with exterior permutation
signs, symmetric lambda multiplicities, and parallel-edge factorials.
The kernel exports exact signed i64 coefficients and their residues.

The selected 45-by-45 evaluation minor has determinant 40935 modulo 65521.
All 4050 entries of both inverse products are checked. Thus the selected
45 integral covariant tensors are independent over Q. The independently
bound character computation gives ambient dimension 45, proving completeness.
The first 19 selected tensors contain a rank-1 lambda bilinear and lie in
the pure-spinor ideal. Independence and the ideal dimension 19 show that
these exhaust that ideal subspace. The remaining 26 tensors form a quotient
basis. Evaluation independence plus the character upper bound is essential:
this is not a claim that a few favorable points prove a polynomial identity.

The first implementation found the expected ranks but failed 13 inverse
checks: two launch grids covered only 512 of the required 2025 entries.
Version 2 expands those grids. The failed artifacts remain bound as history.
No mathematical condition or residual threshold was relaxed.

All four validation modes pass: memcheck 57.998491s, synccheck 1.267084s,
normal execution 1.031495s, replay 1.058366s. Payload SHA256:
974fe0c4c953e63fa2a3710c2500f65bad38e573633dd34dfea237f79df87dcd.
There are 540672 bilinear symmetry checks, zero sampled unspanned entries,
and zero inverse residuals. The maximum parallel-edge factor is 14400,
maximum list size 28, and maximum number of fourfold vector labels is 5.
The contract bounds every exact accumulated coefficient below i64 capacity.

Coefficient arithmetic, basis selection, and inverse checks run on GPU.
Compilation, orchestration, binary I/O, and hashing use CPU. The actual
26-by-19 gauge differential and global source comparison are not outputs
of this basis producer. Neither irreducibility nor a normalized published
superfield comparison is proved here.
