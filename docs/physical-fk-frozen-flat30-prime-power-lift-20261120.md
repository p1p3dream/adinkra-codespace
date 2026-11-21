# Prime-power lifting for the fixed PBW30 gauge solve

The [completed rational reconstruction](physical-fk-frozen-flat30-quadratic-complete-exact-20261120.md)
now verifies the two lifts in characteristic zero. This note
preserves the prime-power calculations used to obtain them.

The 23,595-dimensional quadratic target now has a normalized lift
of the signed root and 417 literal pivot equations modulo
\(16381^{192}\), a 2,688-bit modulus. A separate verifier
reassembled the saved digits and directly evaluated the original
integer root equations and the exact Gaussian literal pivot rows.
All 727,950 root rows and all 417 pivot rows vanish modulo that
power. This is not yet a lift in characteristic zero or a check
of the entire literal layout at this precision.

An additional independently reconstructed set of 64 literal rows,
32 metric and 32 three-form, all outside the fitting pivots, also
has exact zero residual modulo the same power. The sampled rows
were required to have nonzero coefficient maps in the reference
field. This control still does not replace the complete layout.

## Reusable exact elimination

The sparse peeler optionally records each pivot row and inverse,
every affected row and multiplier, and the surviving normalized
tail representatives. On the actual H25 input the tail and basis
plan match the original untraced bytes. Two nonhomogeneous right
sides independently reproduced all 162,709 tail rows, then the
original planted vectors. Changing a pivot right side gives
201 bad original residuals.

The 4090 exports the exact compact factors from its existing row
sketch. The record contains the historical row exchanges and
each local lower panel before subsequent panel exchanges. The
replay applies those exchanges panel by panel; treating the local
panels as a single unswapped lower triangle would be wrong. The
full test reused 739 compact panels and 175 nontrivial row
exchanges on the 12,000-column tail. Both right sides were then
solved back in the original 167,056 coordinates and substituted
in every original row. The compact replay took 0.79 seconds,
including reading the factors. The sparse forward and backward
replays took 0.05 and 0.01 seconds on the same fixture.

## Lifting the common normalization

The earlier integer basis is kept in its own coefficient
coordinates. The degree-three blocks are stored in literal source
coordinates, with their normalized free entries read from the
verified root identity rows. The 417-row Gaussian square is
inverted once in each embedding of the residue field.

For the cleared integer equations \(M x=b\), save the exact carry
\(c_j=(b-Mx_j)/p^j\). Solve for the next digit \(u_j\) modulo
\(p\) using the saved root factors and the small literal solve.
Update the carry by the exact division
\(c_{j+1}=(c_j-Mu_j)/p\). Each update tests divisibility on all
signed root and literal pivot rows, not just the CUDA sketch.
The large root basis products use bounded exact GPU arithmetic.
The prepared run added about 14 bits per digit in roughly one
second. This reuses one factorization; it is not an independent
prime benchmark.

The prime-power data can be combined with all other coprime field
residues before rational reconstruction. Four independently
paired fields remain held out. A recovered candidate still has
to pass the direct signed root verifier and the full literal
coefficient-bound verifier. The 7,865-dimensional family uses
the same scheme at 257, with its separately checked 233-row
normalization.

The first combined trial, with 96 lifted digits and the coprime
field data, reached 2,636 bits. None of its 61 candidate common
denominators passed the independent coefficient holdouts.
The 192-digit combined trial is separate. The smaller family's
first finite-prime-only trial at 212 bits likewise produced no
candidate passing its independent holdouts.
Its first combined test at 1,165 bits also produced no candidate
passing the independent coefficient holdouts.

[Factor checks, digit hashes, and independent residue replay](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-flat30-prime-power-20261120/).
