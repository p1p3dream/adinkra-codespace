# Equation architecture after the polynomial metric-lift obstruction

The fixed two-constraint carrier already has a finite **on-shell
equation selector**. On its intrinsic nonzero-null image fiber
`N_sigma=I_sigma/sI_sigma`, the global polynomial equations

```
s = p² = 0,
H(p)Q = 0,
Delta_abc = p_[a J_bc] + (1/48)(Gamma_abc C)_ij Q_i Q_j = 0
```

have joint kernel exactly the physical `44+84|128` module, for either
sign branch. This is the corrected v2 theorem in
`docs/constrained-construction-global-superspin-selector-theorem-v2-20260913.md`.
Its proof uses the intrinsic image lattice and the scalar-isotypic
base-change repair; it does not mistake `im(Fhat mod s)` for
`I_sigma/sI_sigma`. The equations are polynomial and stable under all
32 supercharges. Recomputing this selector would not address the
current missing step.

There are now four distinct certified facts:

1. The old `175|320` field-level gauge quotient maps injectively into
   `I_sigma` at generic nonnull momentum.
2. One old gravitino image generates **all 120** Clifford blocks of
   `I_sigma` there. No proper strict submodule of this fixed carrier
   retains these exact old images.
3. The frozen old supersymmetry laws cannot intertwine that injection:
   one fermion gauge-quotient closure defect has rank 145.
4. No Lorentz-equivariant polynomial metric source map from the
   unrestricted tracefree `H65` into the scalar parent can generate
   the physical null socle. The explicit 32-label cyclic bridge fixes
   the previously questioned momentum-boost sign, so this includes
   same-grade higher-derivative repair of `J_sigma`.

These facts are compatible. The equation selector exhibits the
physical module **inside** the carrier, but the certified old metric
potential lift does not identify its physical 44. A supercharge-stable
equation kernel is not an off-shell auxiliary-field action, and the
selector does not by itself reproduce the linearized Einstein,
three-form, and Rarita-Schwinger equations as a variational system.

## Smallest honest new contract

The next construction must choose one of two different arrows and
state its domain, gauge quotient, grading, and locality before GPU
work:

**Curvature comparison.** Build a polynomial Lorentz/supercharge map
from the already complete on-shell curvature module
`Pbar=im F_C`, generated in sectors `330,1408,1144`, to the selector
kernel in `N_sigma`. First compare one physical scalar Morita line and
its boost/engineering twist. A nonunit or inconsistent twist excludes
a global polynomial isomorphism; a unit match is only a normalization
anchor, not a completed map. Next transport all three curvature
generator spaces and their saved relations. This does not demand a
polynomial map from an unrestricted metric **potential**, so it is
not contradicted by the metric-lift theorem.

**Auxiliary/equation presentation.** Introduce an explicit field and
gauge/constraint complex over `Q[p]` whose equations reduce to the
selector on the nonzero null cone and whose auxiliary equations can be
eliminated to the old linearized field equations. Specify the
representations, differential degree bounds, maps, syzygies and
`Q` transformations before solving. The first exact screen is the
P04 20-coordinate defect quotient: the proposed auxiliary
factorizations must span its frozen class. At the `(0,0),p=e0`
fermion-return slice, any correction through one total intermediate
auxiliary space under frozen old-old laws has rank at least 145.
Passing this necessary screen would not establish closure or an
action.

Neither arrow is presently bound by complete operators. Character
matching alone is not a comparison map, and a generic 120-block
Clifford module is not a finite auxiliary presentation. No further
large GPU calculation is justified for these arrows until one of the
two source-to-target operator contracts is fixed.
