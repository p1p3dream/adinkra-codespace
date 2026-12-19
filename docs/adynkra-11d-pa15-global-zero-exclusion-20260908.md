# PA15: exclusion of global source-D zero identities

Date: 2026-09-08

## Result and scope

The saved 15-dimensional coefficient space contains no nonzero global
all-spinor source-D zero identity of the declared q1 PA family. This is a
restricted exclusion, not a common-parent nonexistence theorem and not a
decision of the full q2 image-compatibility problem.

The numerical certificate is
`results/pa15_restriction_v1/restricted.json`, with the retained matrices in
`results/pa15_restriction_v1/restricted.bin`.

This closes the proposed promotion of the existing bounded 15-space to
global zero identities. It does not construct the 1362 by 30 Hom matrix.

## Keep the three maps separate

Let `c=N z`, where N is the exact saved 30 by 15 candidate basis and z has
constant coefficients in Q(i). Let X_c denote the q1 three-form parent map
with coefficients c. Define

    Y_c = D(d X_c).

Here d is the spacetime exterior derivative and D retains its spinor output
index. The existing q1 PA archives contain selected degree-16 coefficient
rows of Y_c at the fixed nonzero null momentum p=(1,1,0,...,0).
They are not raw X_c coefficients. They are also not the degree-17 residual
used to discover N.

The source definitions identifying those rows are:

- `eleven_dimensional_common_parent_leading_a3_curvature_rows.rs`: the
  declared common row equation is `D(d P_A) - Eq3.1g(curl P_psi)`;
- `common_parent_q1_null_post_operator_cuda.cu::append_kernel`: PA source
  masks of degree 15 acquire the derivative bit to produce degree-16 rows;
- `common_parent_q1_pa_degree17_eq31g_image_cuda.cu::scatter_archive`: the
  old experiment adds a further exterior bit, sums predecessor archives,
  and tests the resulting degree-17 slice against the Eq3.1g image.

The old exact report remains correct on its declared slice. Its zero kernel
does not say Y_c is zero, or that every full superspace derivative of Y_c is
zero. Those would be strictly different tests.

## New GPU calculation

Write M for the selected archived coefficient evaluation of Y. The new
program computes M N directly, without constructing new Hom projectors.

It verifies the exact candidate payload hash, its shape and denominators,
and the identity submatrix at its frozen free columns. It then streams eight
immutable q1 archives, verifies each full archive hash, checks row typing,
replays complete modular factor runs, multiplies by N on the GPU, and
maintains a rank accumulator for each of the three pinned Gaussian fields.

Accumulated ranks:

    1, 5, 9, 10, 10, 10, 14, 15

Final ranks are (15,15,15). The retained 15 by 15 minors have determinants:

| Prime | Determinant, as real and imaginary residues |
|---|---|
| 1073741783 | (0, 770661881) |
| 1073741723 | (0, 55651125) |
| 1073741719 | (0, 599793988) |

A separate elimination routine replays each retained minor. Duplicating
one retained row reduces each rank to 14, detecting the mutation. Scientific
arithmetic, rank selection, factor-run reduction, and input hashes run on
the GPU. The host handles descriptors, I/O and publication.

The underlying exact rational operator interpretation and admissible modular
reductions are inherited from the content-bound q1 lossless authority. This
run replays modular factor runs, not a new rational reconstruction of every
factor. The candidate denominators are checked at all three primes. A
nonzero admissible modular minor establishes the corresponding nonzero
minor over Q(i). Therefore

    ker(M N) = 0.

The measured final GPU-program wall time was 14.5678 seconds. Compilation,
checkpoint recovery, investigation and publication are not included.

## Why this closes the global-zero question

There are two distinct potential global-zero claims. Both are excluded.

### Claim A: every source derivative of X_c vanishes

Spacetime d commutes with the flat spinor derivatives, so

    D X_c = 0  =>  D(d X_c) = Y_c = 0  =>  M N z = 0.

The retained minor implies z=0. The same direct argument excludes Y_c=0.

### Claim B: every further source derivative of Y_c vanishes

Use the flat superspace algebra, not its exterior-only leading symbol:

    {D_alpha,D_beta} = i B_alpha_beta(p).

If every D_alpha Y_c vanishes, applying a second derivative gives

    i B_alpha_beta(p) Y_c = 0.

At the pinned nonzero null momentum, B(p) is not the zero matrix. The GPU
checks the frozen gamma payload, constructs B(p), and finds 16 nonzero
entries with zero symmetry residuals. In that gamma basis B_00=2. Hence a
nonzero scalar multiple of Y_c must vanish at this momentum, so Y_c=0 and
again M N z=0 implies z=0.

This reasoning is invariant under invertible spinor basis changes. It does
not identify gamma-basis index zero with a particular B5 source-mask bit.
It does not transplant a Cartesian derivative matrix onto a different source
basis. The repository also contains a Fock convention with `2 i B` rather
than `i B`; that nonzero normalization gives the same injectivity argument,
but the two literal operators must not be equated.

The algebraic implication is a proof, not an additional numerical scan.
The finite coefficient witness establishes that no nonzero member of this
particular candidate space can satisfy its necessary consequence. A global
polynomial zero identity must vanish after this specialization. Conversely,
a zero at one specialization would not prove a global identity.

## What is not concluded

- No claim that the original degree-17 summed exterior test has zero kernel.
  Its reported kernel remains 15-dimensional.
- No claim that N is excluded from a global nonzero Eq3.1g image condition.
  An image-compatible vector need not be a source-D zero vector.
- No claim that the complete coupled q2 system has zero kernel. Other
  component blocks may cancel nonzero PA responses in that system.
- No completeness claim across other momentum orders, parents, compensators,
  constrained source modules, or nonlocal operators.
- No computation of all 1362 Hom rows and no irreducibility or off-shell
  closure theorem.

The remaining coupled problem must carry any nonzero source-D images and
test their target membership. It must not use the old bounded zero as a
global zero route. The unfinished Hom machinery can remain paused unless
that separate problem needs it.

## Provenance and replay

Candidate basis SHA-256:
`2f008f49e78fa0e0f7615d60948e1ab31a5a11e38653d81fbfdc419309034707`.

Retained witness SHA-256:
`47441a9249063a15406866dc7a61c33c23683c845af825ce0bde103f5ac920f4`.

Source SHA-256:
`f3657148f65f916f5da1bac2e62430ece1662c90f8c1a8619c75a868831e4ca3`.

The recovered projector checkpoint is 215 completed jobs and 397 non-scalar
rows. Its files were copied locally before this calculation. No remaining
projector job was restarted.

Compile in the complete `adinkra-codespace-gpu-f-descent` source tree, which
provides the included device SHA utility:

```sh
nvcc -std=c++17 -O2 -arch=sm_89 \
  cuda/common_parent_q1_pa_candidate_restriction_cuda.cu \
  -o results/pa15_restriction_v1/restrict_gpu

results/pa15_restriction_v1/restrict_gpu \
  results/q1_pa_degree17_predecessors_02ffff00_0/degree17_exact_kernel_candidate_v2.bin \
  results/pa15_restriction_v1/archives.tsv . \
  results/pa15_restriction_v1/restricted \
  cuda/common_parent_q1_pa_candidate_restriction_cuda.cu \
  results/universal_covariant_inventory/direct_spinor_superderivative_gamma_v1.bin
```

The streamed restriction was run twice, once before adding the gamma check
and once afterward. Both produced the same ranks, minors and witness hash.
The built-in duplicate-row mutation ran successfully. A separate expanded
malformed-input regression script was prepared, but its remote launch failed
when LAN SSH became unreachable again. It is not reported as executed.
