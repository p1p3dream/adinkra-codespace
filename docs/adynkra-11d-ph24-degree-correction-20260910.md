# Ph24 degree correction and calibrated physical target factors

## What this run settles

The q2 Ph potential uses Sym2 momentum, not Sym3. All five required
intermediate channels now have complete carrier frames and reciprocal tables:

| System | Intermediate | Source copies | Full intermediate states | Nonzero physical curvature routes |
| --- | --- | ---: | ---: | ---: |
| 289 | 00000 | 1 | 1 | 0 |
| 291 | 01000 | 3 | 55 | 0 |
| 292 | 02000 | 8 | 1144 | 1084 |
| 296 | 21000 | 9 | 2025 | 2116 |
| 297 | 40000 | 3 | 935 | 1161 |

These are target factors, not 24 assembled source columns. Route counts are
nonzero `(Riemann row, intermediate state)` pairs over three residue fields,
not ranks or numbers of independent equations.

## Correct grade

The inventory's q is momentum order in `p^q D^(w-2q) Psi`. For the physical
h/psi sector, the q2 curvature equation is

```
Fh (D_plus Ph_q2 + D_minus Ph_q1 - Q_hpsi Ppsi_q2)
```

The source widths are 24+14+109=147. Every term has bidegree p^4 D^14 after
Fh. The repaired q1 Ppsi57 export belongs to the preceding degree-16 row.
This supersedes the ungraded 404-column proposal. Additional physical
sections remain a category/binding obligation, not an assumed zero.

## Gauge calibration and momentum variance

An independent device polynomial check uses all 3025 Riemann rows and all
55 Cartesian two-form basis vectors. The two-form construction
`h_ab = p_a p^c B_bc + p_b p^c B_ac` has identically zero curvature. For the
scaled scalar traceless construction `11 p_a p_b - eta_ab p^2`, curvature
is `-p^2 Fh(eta)`. Thus both channels vanish at the selected null momentum.
The scalar is not a generic-momentum zero. Coherent mutations were detected
for all 56 calibration vectors, with no polynomial overflow.

The new reciprocal tables are interpreted as maps `Sym2(V) tensor M -> h`.
The physical lower-vector join C/2 sends weight-coordinate `u_1=-2i` to
`p=(1,1,0,...,0)`. The GPU checks this equality directly. Its pure Sym2
coefficient is -4, cancelling the target join's denominator 4.

Both calibration channels then have zero curvature routes. Substituting
weight 0 instead produces 1 scalar and 69 two-form routes, so that alternate
substitution cannot be used as vector coordinates with this physical join.
This does not, by itself, invalidate historical uses of weight-0 values as
**dual functionals**. Variance and pairing must be matched at every boundary.
The old null-support numbers in Frobenius headers are retained as diagnostics,
not accepted physical-curvature support.

## Complete frames, not highest-weight fragments

The initial adapted Sym2 implementation retained only the intermediate states
needed at the highest weight, while declaring the full dimension. Those
endpoint-only trial outputs are diagnostic and must not be consumed as full
reciprocal maps. Accepted files have header version 3 and full intermediate
parents, roots, divisors, weights and words.

Highest-domain pairs are sorted on device before elimination. Atomic endpoint
expansion otherwise changes free-column ordering between runs. The sealer
requires byte-identical highest-payload replay after this canonicalization.

The target frame is reconstructed from its own parents, roots and divisors
before the Cartesian join. No equality with a separately ordered 65-state
frame is assumed. Each reconstructed target has zero Lorentz trace.

The scalar highest domain is one-dimensional with rank zero. A coefficient
perturbation cannot test its raising kernel, so its highest-vector mutation
count is zero by design. Independent physical curvature mutations provide
its negative control. Other highest systems retain nonzero raising mutations.

## Exactness and performance boundaries

- Highest intertwiners: three-prime kernel agreement, rational reconstruction,
  exact integer raising residuals and overflow gates.
- Reciprocal construction: device Gram checks, exact inverse verification and
  reconstructed rational terms. The reported reciprocal-identity check is
  Gram-derived, not an independent replay of the entire serialized R table.
- Physical join: three residue fields, exact coordinate and trace checks,
  and an independent scatter replay with zero comparison residuals.
- Four source channels, manifest ordinals 0, 2, 8 and 13, are gauge-zero at
  this null momentum under these calibrated maps, independent of descendants.
- Nongauge source descendants, their dual pairing, derivative insertion and
  relative normalization have not yet been composed. No coupled rank exists.

Coefficient construction, PBW path normalization, Gram arithmetic, joins,
reductions and numerical comparisons execute on the GPU. CPU work is file
I/O, hashes, representation-weight scheduling, launch control and metadata.
Compilation is also CPU work. This is not a zero-CPU process.

The physical join benchmarks blocks 128, 256 and 512 after warmup. Its
nongauge composition kernels take approximately 0.4 to 1.0 ms per channel on
the tested workstation. This measures those kernels, not total pipeline
runtime, and does not prove a globally optimal implementation. Full frame
construction takes seconds. No long-running job is needed for these factors.

`inclusion_workspace_bytes` is a named component allocation estimate, not
peak process VRAM. The legacy binary `peak_bytes` field carries that same
component estimate and must not be reported as total peak usage.

## Follow-up: source contribution settled by a smaller witness

The September 11 follow-up binds the source adjoint convention and obtains
three highest-weight minors of sizes 3, 9 and 8. A source-weight certificate
proves that q1 Ph torsion and q2 gravitino columns vanish on those 20 rows.
The resulting 20-row restriction of the declared 147-parameter equation has
rank 20 and forces all 20 nongauge Ph q2 coefficients to zero.

See `adynkra-11d-ph24-triangular-minor-20260910.md` and
`results/q2_ph24_highest_minor_v1/report.json`. This supersedes the need to
expand all 20 source operators merely to settle this sector's Ph question.
The original factor manifest remains a historical stage receipt; its
source-join-incomplete flag describes that earlier stage.

## Artifacts

- `cuda/q2_ph24_gauge_channel_certificate.cu`
- `cuda/q2_ph24_sym2_highest.cu`
- `cuda/q2_ph24_sym2_frobenius.cu`
- `cuda/q2_ph24_physical_join.cu`
- `results/q2_ph24_degree_correct_v1/manifest.json`

The manifest distinguishes accepted factors from diagnostics and binds file
hashes. Earlier frozen inputs and unrelated workloads are preserved.
