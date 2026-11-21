# A specific target extension after the null spin-two obstruction

September 11, 2026.

## What was tested

The h/psi obstruction used a target fermion in the 320-dimensional gamma-traceless
vector-spinor representation. Its doubled first-weight and first-two-weight-sum
bounds are 3 and 4. These were too small to reach the leading graviton witness rows.

There is a specific other component of a spinor derivative of a traceless symmetric
graviton:

```
S tensor h_65 = 320 + 1760.
```

The new device test constructs the Lorentz projector onto the 1760 component on
the whole 2,112-dimensional symmetric tensor-spinor ambient space. This is not a
projector commuting with all supercharges and is not a superfield splitting result.
It is also not the ambient antisymmetric gravitino curl: `exterior^2(V) tensor S`
has the same total dimension 1760 but is a different representation space.

## Exact projector

Let T_ab be a symmetric tensor-spinor. Write

```
(Gamma T)_b = gamma^a T_ab
(B chi)_ab = gamma_a chi_b + gamma_b chi_a
tr T = eta^ab T_ab.
```

The Clifford identity gives

```
gamma^b (Gamma T)_b = tr T
Gamma B chi = 13 chi - gamma (gamma dot chi).
```

Consequently

```
P_1760(T) = T - (B Gamma T + eta tr T)/13
```

is both gamma-traceless and trace-free. It acts as the identity on the gamma kernel,
so it is idempotent. On the trace-free 2,080-dimensional subspace, its complement is
`B Gamma/13` and has dimension 320.

The explicit highest vector `x^2 tensor s_highest`, for isotropic highest vector x,
is gamma-traceless. Its highest weight is `[2,0,0,0,1]`. The exact Weyl dimension
is 1,760, matching the projector rank; this identifies the kernel with that Cartan
component, not merely an unidentified subspace of that dimension.

## Device checks

`results/h_spinor_1760_projector_v1/report.json` binds the source and two replays.

- Constructs eleven explicit 32-by-32 complex Clifford generators on the device.
- Checks every Clifford anticommutator on every spinor basis vector.
- Constructs all entries of the 2,112-by-2,112 integer numerator `13 P`.
- Checks `Gamma P=0` and `tr P=0` on every ambient basis column.
- Uses those full operator identities and the displayed formula to establish
  `(13P)^2=13(13P)`, without an unnecessary dense cubic matrix multiplication.
- Obtains projector trace numerator 22,880, hence rank 1,760.
- Computes exact Weyl dimensions 1760,320,65,32 using reduced integer fractions
  with overflow guards.
- A changed projector entry fails both the gamma and trace checks.
- Benchmarks 128,256,512-thread launch configurations for construction plus
  annihilation checks. Coefficient arithmetic and checks remain on the GPU.

The initial Clifford model is complex Euclidean. The subsequent physical-basis
join is now complete in `results/h_spinor_1760_physical_join_v1/report.json`.
It reconstructs the pinned Majorana recipe, applies the covariant-vector Wick
factors, and compares all 4,460,544 entries of the transported projector exactly.
Both basis inverse identities, Lorentz Clifford relations, charge bilinear
symmetry, gamma annihilation, trace annihilation, and rank normalization pass.
Omitting the Wick factors or replacing C-Gamma by bare Gamma is detected.

The current Majorana source had drifted from the historical certificate. The join
therefore uses the saved source from Git revision
`6a39a5e5876bad61d7042c1fca56f882dcbe001c`, not the changed working-tree file.
The report binds both historical source snapshots and the exported basis payload.
This is not yet a full replay of the Q_hpsi export normalization. An actual
lower-spinor derivative D_lower h must first be converted with C inverse before
applying the upper-spinor projector.

## What this changes, and what it does not

The 1760 highest weight has first coordinate 5 and first-two sum 6. Its degree-q
momentum source can therefore reach bounds `2q+5` and `2q+6`, exactly the rows
that excluded the old 320-only target. The weight-separation obstruction does
not apply unchanged after this extension.

Indeed, for any trace-free spinor derivative T=D h there is a Lorentz identity

```
T = B (Gamma T/13) + P_1760 T.
```

Defining a 320 component and a 1760 component from these two projections restores
the algebraic target space of this single h row. That identity alone is almost
tautological. It does not establish the next supercharge arrows, gauge constraints,
auxiliary status, full supersymmetry closure, or the required physical spectrum.
The extra component must not simply introduce unwanted propagating states.

## Next bounded experiment

1. Completed: join the projector to the pinned physical gamma basis. Still bind
   the actual lower-spinor derivative and Q_hpsi normalization before reuse.
2. Specify which constraints make the added 1760 field auxiliary or gauge, and
   whether those constraints preserve the required h-row identity.
3. Compute the next reduced supercharge maps and test closure with those constraints.
4. Completed controls: recover the 4D chiral/antichiral/linear splitting and test
   the linearized conformal-supergravity prepotential/Weyl gauge complex.
   The Poincare compensator action is not included. See
   `adynkra-11d-local-versus-rational-splitting-20260911.md` for scope and receipts.

This targets the actual missing representation channel. It is more informative
than extending the already obstructed fixed-weight 320-only parent search.

### Located inputs for the physical-basis join

The existing `eleven_dimensional_clifford.rs::gamma_matrices` uses the same ordered
Pauli tensor-product construction as this test. The historical physical Majorana
recipe is in `src/eleven_dimensional_majorana.rs`: Wick rotate axis zero, construct
the involution from axes 2,4,6,8,10, then enumerate its two-state orbits in increasing
first-index order to obtain S and its half-integral inverse. The relative graviton
report binds that source to SHA-256
`14ce0d232b5dcc71dee945dda69dd93ce22787267d3e8f3bad6ae17c3a15c782`.

The h/psi coefficient convention also uses the charge-conjugation bilinear
`C Gamma`, not bare Gamma. The join must preserve that distinction. A matching
Clifford signature alone is not an adequate physical-basis replay.
