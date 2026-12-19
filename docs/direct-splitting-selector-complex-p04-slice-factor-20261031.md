# Physical null selector complex and the first auxiliary factor

The [global superspin selector theorem](constrained-construction-global-superspin-selector-theorem-v2-20260913.md)
already supplies the finite polynomial equations selecting the physical
`44+84|128` module on the nonzero null cone. The present construction
packages that theorem as a gauge/equation complex and supplies an exact
minimal factorization of the first frozen component closure defect. It
does not supply an off-shell auxiliary multiplet or an action.

## Intrinsic on-shell complex

Work in the split generic-null DVR `O` with uniformizer `s=p²`, and
choose either actual two-constraint source branch `C_sigma`. Set
`I_sigma=Fhat120(C_sigma)` and

```
C0 = C_sigma/s C_sigma,
I0 = I_sigma/s I_sigma,
Fbar: C0 -> I0,
G0 = ker Fbar.
```

The map `Fbar` is onto by right exactness. Since `I_sigma` is a
torsionfree finite `O`-module, it is free, so the source kernel
specializes without a hidden `Tor_1(I_sigma,k)` term. The gauge
relation `G0` is precisely the kernel of the intrinsic map, not the
kernel of the pointwise matrix `Fhat120(p_null)`.

On `I0`, form the polynomial equation map

```
E = (H(p)Q, Delta_abc),
Delta_abc = p_[a J_bc] + (1/48)(Gamma_abc C)_ij Q_i Q_j.
```

The mass-shell equation `s=0` defines the base and is not put into
`G0`. Let `T0=im E`, equipped with the induced supercharge action.
This is well-defined because the frozen exact identity
`12[Delta_abc,Q]=H(p)^T Gamma_abc Q` and the null slash algebra make
`ker E` stable under all 32 supercharges. Equivalently, on the
two displayed equation components the supercharge action is
triangular: it preserves the slash equations and sends the variation
of `Delta` into their row span. The map `E` is a genuine chain map
into this target, with the exact action
`Q_alpha^T(E x)=E(Q_alpha x)`, and so is `E Fbar`. The exact cohomology is

```
ker(E Fbar)/G0  ~=  ker(E:I0->T0)  ~=  (44+84|128).
```

This is a complete on-shell **image/gauge/equation identity** on the
nonzero null cone. `T0=im E` and `G0=ker Fbar` are not finite free
polynomial presentations; the cone origin, a global component
curvature comparison, auxiliary elimination, and a variational
Einstein/Rarita-Schwinger system are not obtained from this identity.
In particular, imposing Euler equations is not disguised as a gauge
relation: the equation map and `G0` are separate arrows.

## Necessary frozen-law auxiliary factor at one slice

The saved P04 defect at charge pair `(0,0)` and `p=e0` is a
`320 by 320` operator on the transverse fermion gauge quotient with
1,790 nonzero entries and rational rank 145. The
[new exact factorization](../results/direct_splitting_p04_pair00_minimal_slice_factor_20261031/receipt.json),
SHA-256 `6c51d8baf427d242690a1afe2a932b6c9a358a136ffd4eea11ffb338056dff66`,
exports sparse matrices
and the [independent exact replay](../results/direct_splitting_p04_pair00_minimal_slice_factor_20261031/independent_audit.json),
SHA-256 `a6ef616f007b5d037a917efd28bb3f0cd35e030e477d12790493801929851fa5`,
checks every product cell and rank 145 at a second implementation boundary.

```
A: Q^145 -> Q^320,    B: Q^320 -> Q^145,    A B = R_00(e0).
```

It reconstructs all 102,400 cells exactly from 674 integer entries
of `A` and 450 rational entries of `B`; denominators are at most two.
The component blocks have at most ten rows and columns. One changed
`A` entry breaks a checked product cell. Rank 145 proves this
intermediate dimension is minimal for **this one plain matrix
factorization**. The replay script is
[`p04_pair00_minimal_slice_factor.py`](../scripts/offshell11/p04_pair00_minimal_slice_factor.py).

The 145-space cannot itself be a `Spin(10)` subrepresentation of the
transverse 320. The saved fermion quotient decomposes as
`144+ plus 144- plus 16+ plus 16-`, and 145 is not a sum of these
irreducible dimensions. Fixing a charge pair breaks `Spin(10)`
covariance, so this is expected.

The [exact Spin(10) hull gate](../results/direct_splitting_p04_pair00_spin10_hull_20261031/receipt.json),
SHA-256 `d0060ad799574b15984fc72218d6cf186a8fb4fbb0000b329c5b8af6d6908c1e`,
sharpens that observation. It uses the pinned 11 spatial signed-permutation
gamma matrices and the standard vector-spinor action
`2J_ab=2J_ab^(vector)+Gamma_a Gamma_b` on the transverse quotient.
The [independent representation audit](../results/direct_splitting_p04_pair00_spin10_hull_20261031/independent_audit.json),
SHA-256 `fbe9b56710b60648fb04d5c34e750b3d3458b3abcfa4c68dda1b95f6cff94012`,
uses separate gamma-trace and `Gamma_0` chirality projectors and finds
nonzero witnesses in each of the four multiplicity-free irreducibles.
It verifies the full spatial Clifford relations, all 460,800 entries
of gamma-trace covariance, and a wrong-vector-sign mutation. Starting
from the 145 exact image columns, closure under all 45 generators has
rank **320** modulo both 65,521 and 65,519 after 1,350 generator
applications. Since 320 is the ambient dimension, this proves the
rational invariant hull is the entire `16+ plus 16- plus 144+ plus 144-`
module. The replay script is
[`p04_pair00_spin10_hull.py`](../scripts/offshell11/p04_pair00_spin10_hull.py).

Thus a covariant correction family with image in this same old
transverse quotient and containing the fixed-pair defect must reach
all four irreducible output summands. This is a **full output-hull
requirement**, not a claim that 320 auxiliary components suffice or
are necessary in every architecture. The old-old transformation laws
and gauge map were frozen for P04. Changing them can change the
requirement.

The hull does not select a smallest auxiliary irreducible. An
auxiliary-to-fermion supercharge map has an extra spinor index, and
its intermediate representation need not be a subrepresentation of
the output 320. The fixed-pair rank gives dimension at least 145 for
one total intermediate path under the frozen architecture, while
the hull says its covariant **output family** must reach all four
types. A candidate representation must pass both tests through
actual coefficient maps; a tensor-product channel count alone is not
a factorization.

## Next falsifiable gate

Propose actual covariant auxiliary source and return maps whose
charge-pair outputs can reach all four `16+/16-/144+/144-` summands.
Test their product on the six exact representative charge pairs at
`p=e0` before attempting all 528. The full-320 output hull does not
fix the auxiliary representation, map degrees, or gauge compensation.
Any prospective map to the superspin selector kernel must also
commute with all 32 charges modulo `G0`, retain the 44, 84, and 128
physical null classes intrinsically, and respect the old component
gauge relations. None of those requirements follows from `A B=R_00`.
