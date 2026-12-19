# Adjacent invariant contraction: frozen gate

Reuse the exact427-term S tensor Lambda14 S Clebsch circuit and five original
01002 source copies bound by the wedge15 seal. Change only the final exterior
map to

```
e_alpha tensor x -> i_(C(e_alpha,.)) x
                    = c_alpha partial_(31-alpha) x.
```

Here C_(alpha,31-alpha)=c_alpha=(-1)^popcount(alpha&21), and partial is LEFT
exterior contraction, with sign(-1)^(occupied indices below31-alpha).
This map is Lorentz-equivariant because C is invariant under the actual
source coefficient action. It is not the momentum term of Q without a
separate source/charge join.

The degree13 01001 highest weight is(3,3,1,1,1), multiplicity two, ambient
weight dimension161432. Load the two original signed16 fixtures in increasing
mask order, divide each by its integer content and make its first coefficient
positive. Export those signed divisors, all normalized target coordinates,
and an exact nonzero2-row minor. Verify BOTH targets against every raising
row in addition to the five reconstructed outputs. Prior fixture provenance
is results/adynkra_11d_level15_bridge_validation.json; current full exact
raising replay and independence are the new acceptance, not a proposal report.

Compute direct contraction while traversing each PBW term, and independently
assemble the32 spinor components before gathering their contraction. Check
all807160 output coordinates, solve the2 by5 multiplicity matrix with the
actual target minor, and replay all coordinates and raising equations.
Perturb a selected output coefficient by+1, detect its nonzero span residual,
and restore. If the whole output is zero, use a synthetic unit coordinate
instead and retain that bounded zero result as such.

The wedge15 arithmetic guards and<3GiB depth-first resource bound apply
unchanged. Every scientific arithmetic operation is on GPU. The matrix rank
uses exact2 by2 minors after common-denominator/content reduction with
explicit pre-product bounds; no overflow or numerical rank is accepted.
The new information is the relation of this kernel to ker(W), not an
assumed full-SUSY splitting. No irreducibility claim follows from two arrows.

Variance binding: tensor_output in the existing Rust coupling producer uses
raised_spinor_index on the free index with positive coefficient, exactly the
same defining S action as on exterior labels. It is not a dual-spinor index.
The GPU independently verifies S^T C+C S=0 for allten simple raising/lowering
matrices, all10240 entries, before any contraction is accepted.
