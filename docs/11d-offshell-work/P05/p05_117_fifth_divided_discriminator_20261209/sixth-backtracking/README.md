# Sixth-order backtracking of the constructed reciprocal representative

On the stipulated 256-state edge, write M=M_minus, N=(M_plus^sharp)^(-1) S, E=M-N. With the same scalar Gram through second order, the primitive is H=E/delta. Since delta is regular, the primitive in the reverse direction is uniquely Hrev= -M^(-1) H N^(-1), also equal to -N^(-1) H M^(-1). In particular both inverse paths cancel as matrices:
M^(-1)H + Hrev N = 0 and N^(-1)H + Hrev M = 0. This remains true after taking the endpoint Ward difference q_dst X-X q_src, with mixed intertwiners differentiated on both sides. The test expands both paths and their returns as free noncommuting words through degree six, for all otherwise unspecified regular coefficients, and verifies the signed adjoint reverses their order. This yields the full backtracking identity through degree five for the divided primitive. It does not require b5 or b6 numerically.

Using M^(-1) at both ends of Hrev instead gives the spurious residual M^(-1)H M^(-1)E. Its first primitive coefficient is delta^5 E3^2. With E3=zI+2K/7, the grade-eight part is independent of the scalar z. Reading the actual pinned 256-square matrices and duals gives (20/539, -10/637, 4/49) in the (Omega,J,U) basis. The control tests all 65,536 cells for the nonscalar-source square at z=0. These are mutation values, not a second physical defect or physical measurements of M6.

This verifies coherence of a forward edge with its own constructed inverse, not a third chart triangle or strict equality of the archived M and N. Physical scope is the 256-state reconstructed edge. The ordinary origin cohomology 583 and matched-image defect 329273 are separate.

To reproduce, decompress the two universal-even tables from the sibling sixth_even_universal_companion archive into an input directory and pass that directory as the sole argument to cargo run --release --offline. Source pins both uncompressed SHA-256 digests.
