# U1234-R5-L1: exact saturation with all 20 target rows

The corrected **pretarget 7+3 system** was run first on the full six-normal chart, with no basis returned. This check now strengthens that same chart with all 20 pinned target conditions. It uses the archive-normalized deviation columns and literal undivided amplitude directions. It is not a result about other row pivots or the zero-amplitude fibre.

## Target construction

After the two normalized deviation solves, assemble the full graph offsets with \(t_L=1\), \(t_R=\rho\), \(s_L=\rho\omega\), \(s_R=\omega\). For the common product \(p=\rho\omega\), the pinned deviations have first column zero and second column fixed by \(z_i\,d_i[:,2]=\mu_i n_{g,i}\). The physical outer row is \((\Gamma_L,-\Gamma_R)J\), where \(\Gamma_R\) is the literal right graph block rather than its signed joined-coordinate version.

For each profile and outer channel compute the literal target table
\[
 z_{ij}[:,1:2]\Gamma_i+s_i z_{ij}[:,3]h_i
             -p\bigl(H_{ij}[5:6,:]+d_i D_{ij}\bigr)
\]
using one-based inclusive ranges. Concatenate the right channels in reversed order. Equality of the two tables gives 16 equations; annihilation of the two-column TN right kernel by the common table gives four more. All of these are imposed on the same \(\rho,\omega\) and the existing unit chart. Only uniquely defined graph and weighted-coordinate variables are added, keeping maximum degree two.

The checker cross-compares all 20 generated rows to an independently assembled literal reference on synthetic off-profile input over \(\mathbb Q(i)[\rho,\omega]\), leaving both scales formal so that every coefficient is checked for that control. This is not evaluation at an archived H witness, or evidence for a normal candidate.

## Exact run

The augmented localized input is 243 generators in 217 variables, maximum degree 2, 3,094 terms, at most 67 terms per generator. The exact run entered degree-three critical-pair fill and has not returned a basis, a unit certificate or a survivor. The pretarget run has also not returned a basis. A future unit certificate for this stronger system would exclude full target-compatible lifts on this chart, but would not imply that the original 7+3 locus is empty.

[Replay and solver input emitter](../../../scripts/offshell11/p05_doublet_carrier_rank4_both_two_nonpure_rank1_targets.py) · [Receipt](p05_doublet_carrier_rank4_both_two_nonpure_rank1_targets-20261202.json).
