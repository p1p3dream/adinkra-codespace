# Minimal massless Clifford module: an irreducibility positive control

September 11, 2026.

## Purpose and boundary

The 16 effective massless supercharges have a known 256-state Clifford module.
This test constructs that module explicitly, proves it irreducible over C, and
checks the Spin(9) Cartan character expected for `44+84 | 128`.
It does not construct an off-shell prepotential or identify its basis with the
existing component Euler-kernel/gauge quotient. Matching characters is not that
missing intertwiner.

The standard branching is recorded in
[Ferrara, Marrani and Trigiante, equation (2.6)](https://arxiv.org/pdf/1206.1255).
The certificate below independently checks an explicit realization.

## Exact Clifford certificate

On eight occupation bits, use the Jordan-Wigner generators

```
Q_(2k)   = Z_0 ... Z_(k-1) X_k
Q_(2k+1) = Z_0 ... Z_(k-1) Y_k,       k=0,...,7.
```

Their anticommutators are `2 delta_ab I`. Each is odd for occupation parity.
Represent every word exactly as `i^phase X^x Z^z` with eight-bit x,z. For all
65,536 ordered subset words, the device:

1. Composes its Pauli label with exact integer phase arithmetic.
2. Checks its action on all 256 states against independent right-to-left
   Jordan-Wigner action, giving 16,777,216 action checks.
3. Verifies that every one of the 65,536 possible (x,z) labels appears once.

Distinct Pauli matrices are orthogonal for the Hilbert-Schmidt form: a product
of two distinct labels has zero trace, while each self-pairing is 256. Thus the
words are linearly independent over C and span the entire 256-by-256 matrix
algebra. Its natural module has no proper invariant subspace and its commutant
consists of scalars. This proves irreducibility of this explicit Cl16 module,
not merely indecomposability inferred from a projector search.

The even and odd dimensions are each 128. Multiplying one generator by i breaks
its square relation. Omitting the last generator produces 32,768 collisions in
the word census. These are deliberate rejection controls.

## Cartan-character check

Choose the eight positive-first doubled Spin(9) spinor weights

```
s_i = (1, +/-1, +/-1, +/-1).
```

For occupation state m, assign doubled weight

```
h(m) = (1/2) sum_i (1-2 m_i) s_i.
```

The device compares the complete multiplicity histogram, not just dimensions:

```
even = character(Sym^2 V9) - 1 + character(exterior^3 V9)
odd  = character(V9 tensor S16) - character(S16).
```

Here V9 has weights zero and `+/- e_a`; S16 has weights
`(1/2)(+/-1,+/-1,+/-1,+/-1)`. The histograms use doubled weights throughout.
The 45 symmetric states minus the trace give 44; the third exterior power gives
84; the vector-spinor minus its gamma trace gives 128. All histogram entries
agree exactly. Full non-Cartan Spin(9) generators and a physical component
comparison map are not exported by this test.

## Reproduction

Source: `cuda/massless_cl16_positive_control.cu`.
Runner: `scripts/run_supersymmetry_projector_benchmarks.py`.
Receipt: `results/massless_cl16_positive_control_v1/report.json`.

The replay payload has header `CL16PC01`, followed by 65,536 triples of little-
endian uint32 (x,z,phase), then two 6,561-entry int32 weight histograms, even then
odd. A histogram coordinate is encoded by iterating `index=9*index+h_a+4` for
a=0,...,3. All coefficient, word, and character arithmetic is performed on the
GPU; the host schedules kernels, copies results, writes receipts, and hashes files.

## Next mathematical join

The component calculation already reports the same physical dimensions from
Euler equations modulo gauge. The first connection is now complete: explicit
cohomology representatives and the metric-from-gravitino arrow, checked modulo
an exported compensating diffeomorphism. See
`adynkra-11d-null-physical-graviton-arrow-20260911.md`.
The other supercharge blocks, their closure, and an intertwiner with this Cl16
model remain. Only that complete comparison would transfer this certificate to
the actual component realization. It still would not settle the constrained
off-shell prepotential problem.
