# The next 1760 derivative: explicit 429 and 4290 Lorentz maps

September 11, 2026.

## Complete inventory

Let Z_ab be the gamma-traceless symmetric tensor-spinor in irrep [2,0,0,0,1],
dimension 1760. Tensoring it with the 32-dimensional spinor gives ten summands,
each with multiplicity one:

| Highest orthogonal weight | Dimension |
|---|---:|
| (2,0,0,0,0) | 65 |
| (2,1,0,0,0) | 429 |
| (2,1,1,0,0) | 1430 |
| (2,1,1,1,0) | 3003 |
| (2,1,1,1,1) | 4290 |
| (3,0,0,0,0) | 275 |
| (3,1,0,0,0) | 2025 |
| (3,1,1,0,0) | 7128 |
| (3,1,1,1,0) | 15400 |
| (3,1,1,1,1) | 22275 |

The dimensions sum to 56,320 = 32*1760. This is a complete decomposition, not
an inference from the dimension sum alone: the B5 spinor is minuscule. Add its
32 weights to the highest weight (5,1,1,1,1)/2 of Z and retain dominant sums.
The minuscule tensor-product rule gives exactly these ten summands once each.
The device enumerates the sums and evaluates every Weyl dimension with reduced
integer fractions and overflow guards. The rule follows from the Weyl character
formula; see [Etingof, section 30.2](https://ocw.mit.edu/courses/18-755-lie-groups-and-lie-algebras-ii-spring-2024/mit18_755_s24_lec04.pdf).

## Explicit tensor maps, not just representation counts

For a second spinor lambda, let bar(lambda)=transpose(lambda) C. Define, for
p=2 or p=5,

```
X_(a; b1...bp) = sum_i (-1)^(i-1)
                bar(lambda) Gamma_(b1...omit bi...bp) Z_(a,bi).
```

Gamma products are antisymmetrized Clifford products; for distinct ordered
indices they equal the ordered product. The displayed wedge sum is unnormalized.
All tensor indices are lowered in this formula, including the gamma indices.

These maps use only invariant tensors, so they are Lorentz equivariant.
Their outputs are antisymmetric in the last p slots, have zero complete
antisymmetrization over p+1 indices, and have zero vector/form trace. The
irreducible targets are therefore the traceless hooks:

```
p=2: dimension 11*C(11,2) - C(11,3) - C(11,1) = 429
p=5: dimension 11*C(11,5) - C(11,6) - C(11,4) = 4290.
```

The gamma-trace constraint on Z and its symmetry make these identities hold.
The finite device certificate also proves them by an orbit-spanning argument:

1. Construct the nonzero vector z0 = 13 P_1760 applied to the ambient (0,0),
   spinor-0 basis vector, in the pinned real Majorana convention.
2. Check gamma trace and metric trace of z0 exactly.
3. Evaluate both maps on all 32 lambda basis states tensored with z0.
4. Check every output trace and complete-antisymmetrization component.

Because Z is irreducible, the Lorentz orbit of nonzero z0 spans it. Equivariance,
together with testing every lambda, transports the zero trace/hook identities
to that spanning orbit and hence to all S tensor Z. This completeness step is
essential: an arbitrary handful of evaluations would not prove the identities.

The two map evaluations have respectively 235 and 2,982 nonzero entries.
Thus the maps are nonzero. Their targets are irreducible, so they are surjective
with ranks 429 and 4290. Each target occurs once in S tensor Z, fixing its
intertwiner up to scalar. These rank statements use equivariance and the proven
irreducible targets, not a claim that a 56,320-column matrix was row-reduced.

## What this enables

There are now actual bosonic correction channels attached to the proposed 1760
fermion, rather than only an enlarged fermion inventory. The same Lorentz
labels occur in relaxed-torsion discussions, but this does not identify the
fields or their engineering dimensions with those torsion components.

The next bounded test is whether permitted couplings from these bosonic hooks
to the old gravitino can reach the certified closure-defect images. A failed
image test would reject that chosen correction channel; passing would still
leave the remaining block equations and auxiliary dynamics to solve.

## Artifacts

Source: `cuda/spinor_1760_bosonic_channels.cu`.
Receipt: `results/spinor_1760_bosonic_channels_v1/report.json`.
Payload header: `Z1760CG1`, followed by int32 z0[66,32], X2[32,11,55], and
X5[32,11,462], all row-major and little-endian. Forms use increasing index
tuples, and symmetric pairs use the order of the physical projector certificate.

This is not a SUSY-invariant splitting, auxiliary-field action, or off-shell
completion. It supplies convention-compatible Lorentz maps for the next test.
