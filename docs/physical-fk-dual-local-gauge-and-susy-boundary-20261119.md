# Exact first local gauge kernel and the component supersymmetry obstruction

19 November 2026. Scope: the dual-typed (H_{320}\oplus\Psi) source from the [boost dictionary](physical-fk-first-gauge-boost-dictionary-20261119.md) and the auxiliary-extended extraction from the [strict-potential solve](physical-fk-dual-typed-strict-potentials-20261119.md).

## Exact first local gauge grade

The independent scale cannot shift algebraically while maintaining Riemann. At the next grade, the momentum-free metric coefficient calculation has rank 352 on all 320 constant H variations and 32 possible one-D scale variations. At each exterior coefficient, the known coordinate-axis injectivity of the constant-metric Riemann symbol applies. Thus H must start at one derivative and the scale at weight two.

At that first allowed grade, the exact typed Riemann constraint matrix has 33,462 rows, 10,758 columns and 257,698 nonzero integer entries. Rank 10,230 over a good prime gives the upper bound 528 for its kernel; 528 rational lifts give the matching lower bound in characteristic zero. The exact hook restriction has rank at least 517 from independently checked minors at three primes. All 11 null vectors agree coefficientwise with the separately constructed dual vector-gauge lifts, with scale variation (-\eta^{ab}p_a\xi_b/11) in target covector coordinates. Direct full hook verification covers all 31,716,399 coefficients and returns zero, with exact mutation detection and all sanitizer modes passing.

The combined first-order kernel is consequently exactly the eleven metric directions. In the auxiliary-extended branch, the strict potential and its gravitino and auxiliary projections also preserve all eleven; adding those blocks therefore leaves this first-order kernel unchanged. There is no additional vertical direction at this order. This is not a specification of the kernel module at all higher grades.

## What the component section cannot do

There is no local polynomial full-superfield lift of either ordinary undressed gauge arrow for this particular extraction. Assign weight one to D and two to p. The H-to-A3 operator has weight three, and the only weight-two part is the scalar A3 block. Each of its 165 raised rank-three gamma matrices is antisymmetric in spinor indices. The Clifford bracket is symmetric, so the scalar block is purely exterior D2, with no pure momentum. The nonzero p wedge B2 arrow cannot occur as the order-two part of the composition with any regular polynomial local lift. The gravitino operator begins at weights four and three on H and the scale, respectively, so its nonzero weight-two gauge arrow p epsilon is below the first possible order. These obstructions concern undressed arrows on full superfields and do not invalidate the component-jet sections.

There is also a direct supersymmetry obstruction to the single-evaluation component quotient. At the reference null covector, give the independent scale first jet D0 Psi value one. The metric and A3 are zero. Use the previously established highest-jet rank 352 of H(D4) and Psi(D3) to cancel the entire gravitino value. This is an element of the kernel of the component extraction. Commuting Q0 past the metric's first-order D registers can see only H of exterior orders zero and two, which are both zero. The metric after Q0 is therefore the pure-scale conformal metric. Its R0202 is -2, and its Pauli-Fierz Einstein image has three nonzero rows, including 18 in row zero. Thus no choice of component section S makes the quotient by the invisible jets and lifted gauge directions carry these source supercharges.

A related dimension bound holds on the unconstrained source superfield at this momentum. Any quotient that both preserves the component curvature readout and carries the source charges must preserve all ordered charge translates of this R0202 row. Restricted to the independent scalar superfield, that row is a nonzero scalar evaluation. The ordered charge translates have independent highest theta-derivative functionals for every subset of the 32 charge labels. They are triangular in theta degree, giving at least 2^32 independent rows in the supersymmetric closure. This bound concerns the specified unconstrained parent and a quotient preserving that readout; it is not a bound on every off-shell 11D formulation.

## Receipts

- [Typed lowest-order kernel](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/dual-typed-first-local-kernel-receipt.json), SHA-256 `fb38b994495a8541ef3ab78d22a3b03f141c2e556710dac294f497ea9cb1d422`.
- [Full-superfield gauge obstruction](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/undressed-superfield-gauge-obstruction.json), SHA-256 `225209f913724753b8ebaa1a68f2281ebe50d46a5cff80fa7993d83c61992227`.
- [Component Ward obstruction](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/component-ward-obstruction.json), SHA-256 `b99be28c7d98f786f5e4795d0629e4328b424f305534e66f3037bab362688f76`.

A [separate exact 352-source construction](physical-fk-alternate-a3-gauge-source-20261119.md) now lifts the full undressed three-form gauge arrow. It is an alternate source, not a cure deduced within the frozen H/scale assembly.
