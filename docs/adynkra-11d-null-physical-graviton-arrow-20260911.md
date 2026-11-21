# Explicit null physical representatives and the metric supercharge arrow

September 11, 2026.

## New deliverable

At the pinned covector `p=(1,1,0,...,0)`, the device exports a concrete
`583 x 256` representative matrix R for `44+84|128`, a left-inverse selector,
the `44 x (32*128)` reduced gravitino-to-metric variation, and its compensating
diffeomorphism. This is an actual component-map calculation, not a character
comparison. It is still only one block of the full supersymmetry action.

## Representatives

Use transverse indices i=2,...,10 and the pinned real Majorana gamma basis.
Let N be the 32-by-16 signed-integer basis of

```
(Gamma^0 + Gamma^1) N = 0.
```

The device constructs N as the +1 eigenspace of `Gamma^0 Gamma^1`, enumerating
signed-permutation orbits in increasing index order. A coordinate selector is
an exact left inverse.

- **h, 44 columns:** the 36 off-diagonal symmetric transverse tensors, plus
  eight diagonals `h_ii=1, h_10,10=-1`, i=2,...,9.
- **A, 84 columns:** the canonical transverse triples `2 <= i < j < k <= 10`.
- **psi, 128 columns:** choose the first eight transverse spinors freely in
  im N, then set
  `psi_10 = -Gamma^10 sum_(i=2)^9 Gamma^i psi_i`.

All longitudinal entries vanish. The complete device checks verify the null
slash condition, gamma trace, metric trace, and `L R=I_256` for the exported
coordinate selector L. These conditions imply the free Euler equations: the
metric and form equations reduce to transversality, tracelessness and p squared;
the Rarita-Schwinger equation reduces to slash psi, p dot psi, and gamma trace.

The selector uses only transverse potential components, so it annihilates the
component gauge image K at this momentum. Thus the 256 columns are independent
modulo gauge. Completeness uses the historical component receipt's Euler/gauge
cohomology dimensions 44,84,128; the large Euler ranks are not replayed here.
That receipt and its relative-normalization dependency are copied and hash-bound.

## The actual metric arrow and its gauge compensation

The historical component normalization is

```
Q_alpha h_ab = i [(C Gamma_b)_alpha,s psi_a^s
                 +(C Gamma_a)_alpha,s psi_b^s].
```

Export the real integer numerator M, leaving the overall i explicit. On every
one of the 128 gravitino representatives and for every one of the 32 alpha
indices, the device constructs the reduced transverse-traceless metric column.
It then verifies all 270,336 entries of

```
M_alpha R_psi = R_h M_reduced,alpha + K_h xi_alpha.
```

The compensator has `xi_0=xi_1=0` and `xi_i=(M_alpha R_psi)_0i` for i transverse.
The null slash identity makes the 0i and 1i variations agree, so the same
compensator removes both. The gamma-trace identity makes the transverse metric
trace vanish. The reduced integer arrow has 2,048 nonzero entries.

The arrow is also well-defined under a change of gravitino representative:
substituting `psi_a -> psi_a+p_a epsilon` changes M by a pure metric gauge
variation with `xi_b=(C Gamma_b)_alpha,s epsilon^s`. This is an exact identity
of the displayed formulas, not an assumption based on ranks.

Replacing C-Gamma by bare Gamma changes 5,376 tested entries. The runner checks
that the Majorana source hash in the historical normalization receipt is the
same one used by the new physical-basis join.

## Payload and remaining boundary

Source: `cuda/physical_null_graviton_arrow.cu`.
Receipt: `results/physical_null_graviton_arrow_v1/report.json`.

Payload header: `NULLQH01`. All following entries are little-endian int32:
N[32,16], selector[16], R[583,256], M_reduced[44,4096], xi[11,4096].
Arrays are row-major; combined arrow columns are `alpha*128+psi_column`.
R columns are h then A then psi. R rows are symmetric h pairs, increasing A
triples, then vector-major psi. Metric columns list the eight diagonal
differences first, then increasing transverse off-diagonal pairs.

Missing for the complete physical comparison: the normalized A-from-psi arrow,
the h/A-to-psi arrows, all supercharge anticommutators modulo gauge/Euler
equations, and the intertwiner to the irreducible Cl16 positive control.
No off-shell closure, prepotential construction, or new physical irreducibility
theorem is claimed from this one block.
