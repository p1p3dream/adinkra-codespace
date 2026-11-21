# PA15 degree-16 target-image obstruction

## Result

No nonzero vector in the frozen PA15 coefficient space satisfies the **degree-16** target-image equation

\[
Y_{Nz}=A_{\mathrm{Eq3.1g}}t,
\qquad Y_c=D(dX_c),
\]

on the eight tested source intervals, even when the gravitino curl \(t\) is allowed to be an arbitrary 1,760-component vector independently on each interval. The stacked obstruction has rank 15 over all three pinned Gaussian finite fields. The characteristic-zero interpretation uses the existing content-bound rational archive authority, as explained below.

This strengthens the earlier zero-route exclusion: nonzero PA responses do not rescue this particular degree-16 image condition. It does **not** decide the different summed degree-17 condition, the complete q2 system, or the existence of an enlarged parent.

The scientific deliverable is `results/pa15_image_obstruction_rust_v2/report.json`. It contains the actual three retained 15 by 15 obstruction minors and their source-interval/target-coordinate provenance. The standalone Rust implementation is `research/pa15-image-obstruction`.

## Equation and domain

Let \(N\) be the frozen 30 by 15 basis, with constant coefficients \(z\in\mathbb Q(i)^{15}\). The q1 archive columns 0 through 29 represent the three-form response \(Y_c=D(dX_c)\), not the raw parent \(X_c\). Each retained interval has one exterior mask of degree 16 and one free source-spinor coordinate. Its target space has dimension \(32\binom{11}{4}=10560\).

Write \(Y_jN\) for the response restricted to interval \(j\), and \(A=A_{\mathrm{Eq3.1g}}\) for the 10560 by 1760 target map. The relaxed coupled problem is

\[
Y_jNz=A t_j\quad\text{for every tested }j.
\]

Allowing each \(t_j\) independently enlarges the allowed target response beyond any specified local \(P_\psi\) ansatz. Thus failure of this relaxed condition excludes every ansatz whose only matching term on these same rows is \(A\,\mathrm{curl}(P_\psi)\). Success would not by itself construct such an ansatz.

For a specified operator-coefficient vector \(b\) and curl map \(T_j\), the actual equation would instead be

\[
Y_jNz-A T_jb=0.
\]

The calculation deliberately eliminates \(t_j\) in the larger space before building \(T_j\). This saves constructing a target ansatz that cannot match the source response anyway. Additional left-hand-side fields, a different derivative grade, or a different target map change the problem and are not excluded by this calculation.

## Exact target annihilator

The existing target convention has \(A_0=-2A\). Set \(G=A_0^T A_0\), using ordinary algebraic transpose. The Rust implementation constructs all 63,360 nonzero entries of \(A_0\) from the hash-bound gamma payload and checks

\[
G^3-321G^2+24444G=381024I
\]

**exactly over the integers on all 1,760 basis vectors**. It also checks the complete Clifford relations of the gamma matrices in the frozen signature convention.

Consequently

\[
H=\frac{G^2-321G+24444I}{381024}=G^{-1},
\qquad \Pi=A_0HA_0^T
\]

is a projector onto \(\operatorname{im} A_0=\operatorname{im} A\). The denominators here are fixed nonzero scalars, not inverse powers of momentum. This target-space projector is not the forbidden polynomial-local supersymmetry projector on the intact scalar superfield discussed in the earlier mathematical note.

Define the integer-scaled annihilator

\[
\mathcal O=381024I-A_0(G^2-321G+24444I)A_0^T.
\]

Then \(\mathcal O A=0\), and \(\ker\mathcal O=\operatorname{im}A\) over the declared characteristic-zero field and the pinned finite fields. The relaxed image problem is equivalent to

\[
\begin{pmatrix}\mathcal OY_1N\\\vdots\\\mathcal OY_8N\end{pmatrix}z=0.
\]

This acts on all candidate combinations, unlike an individual-column rejection test.

## Numerical certificate

The accumulated ranks, identical in all three fields, are

\[
1,5,9,10,10,10,14,15.
\]

The final retained determinants are:

| Prime | Rank | Determinant, real and imaginary residues | Duplicate-row rank |
|---:|---:|---:|---:|
| 1073741783 | 15 | (0, 124146363) | 14 |
| 1073741723 | 15 | (0, 1033264845) | 14 |
| 1073741719 | 15 | (0, 278964141) | 14 |

A separate Gaussian elimination routine verifies each retained minor, independently of the incremental row accumulator. The report retains the original, unnormalized obstruction rows, not merely the echelon pivots. No nullspace remains in any of the three fields.

## Validation and provenance

The run verifies the frozen candidate hash, its shape and free-column identity submatrix, and all candidate denominators at the three primes. It verifies the manifest hash and each full archive hash, internal body and reduced-row hashes, row types, source mask and free-spinor labels, duplicate coordinates, contribution-run boundaries, and every modular factor-run sum. All 87 archived columns are validated even though only PA columns 0 through 29 enter the candidate restriction.

An archived gravitino positive control uses column 30. Across the tested intervals it has 168 nonzero coordinates per finite field and **zero image-obstruction residuals**. This checks the correspondence between the reconstructed target-image convention and an actual archived gravitino response, rather than only testing artificial vectors.

Changing 24444 to 24443 fails the exact target inverse identity in 96,800 basis/output coordinates. Duplicating a retained minor row reduces rank to 14 at every prime. A wrong manifest hash is rejected before any output is created. A second complete run reproduces the scientific report exactly after excluding elapsed time.

The standalone crate has four passing unit tests: Gaussian inversion, cancellation between individually nonzero columns, full-rank and duplicate-row minors, and malformed candidate rejection. The full integer operator check and archived positive control run as mandatory gates of the executable.

Input bindings:

- Candidate basis: `2f008f49e78fa0e0f7615d60948e1ab31a5a11e38653d81fbfdc419309034707`.
- Gamma payload: `93f4200583654637e547ab699042b0c6d6550b9dceac18f834b0b409043ae1d1`.
- Eight-archive manifest: `2560852e2d309e57532b88a74dcb44f183ed84188e5677148b6d3915c66f9d3e`.
- Rational archive authority: `results/pa15_restriction_v1/adynkra_11d_common_parent_q1_full_lossless_replay_v2.json`, SHA-256 `6edbcb70f6d4738c5ff1403539855f57e6faa15f5f2428472d57a4db588747ae`.

The new run replays finite-field factor contributions. It does not reconstruct every original rational factor. Its characteristic-zero exclusion therefore relies on the existing rational meaning and admissible reduction of those content-bound archives. Given that authority, a nonzero modular minor proves a nonzero minor over \(\mathbb Q(i)\). Zero modular residuals would not alone establish a characteristic-zero solution.

## Scope relative to the remaining q2 problem

The older degree-17 calculation applies an additional exterior operation, sums 17 predecessors, and tests the resulting expression against the target image. Its 15-dimensional kernel is not contradicted by the present result. The current degree-16 response is not interchangeable with that summed expression.

The remaining q2 calculation must specify its complete response map \(B\), its matching target map \(T\), and all coupled coefficients before a cokernel can be taken:

\[
BNz-Tb=0,\qquad \pi_{\operatorname{coker}T}BNz=0.
\]

Here \(T\) must contain the actual allowed coupled response, not a guessed curvature map, and \(B\) must include the relevant superspace terms and source-basis transformations. One cannot replace \(B\) by the archived \(Y_j\), treat the null superderivatives as nilpotent, or discard cancellations with other blocks.

The practical conclusion is precise: **do not construct additional \(P_\psi\) candidates merely to match this PA15 degree-16 response through the unchanged Eq.3.1g target map.** That relaxed problem is already excluded. Work on a genuinely different q2 route must first state its typed equation and why the new response escapes this obstruction.

## Source definitions

- `src/eleven_dimensional_common_parent_leading_a3_curvature_rows.rs` in the complete source tree: the common-row equation `D(d P_A) - Eq. (3.1g)(curl P_psi) = 0`.
- `cuda/common_parent_q1_ppsi_pref_curl_export_cuda.cu`: target basis convention and the inverse polynomial used as the starting formula. The present run verifies that identity on the entire target-domain basis.
- `cuda/common_parent_q2_q1_pa_eq31g_image_batch_cuda.cu`: earlier individual-column image test. Its column-wise failures were not a rank certificate for the PA15 span.
- `cuda/common_parent_q1_pa_degree17_eq31g_image_cuda.cu`: the different summed degree-17 construction.
- `docs/adynkra-11d-pa15-global-zero-exclusion-20260908.md`: earlier zero-route result and its limitations.

The complete source tree used for these definitions and coefficient archives is `/Users/brandon/code/adinkra-codespace-gpu-f-descent`. No running job was changed or restarted.
