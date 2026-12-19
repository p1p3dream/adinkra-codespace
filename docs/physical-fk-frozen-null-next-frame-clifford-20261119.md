# The corrected active Clifford kernel in the next frozen null frame block

19 November 2026. This replaces the earlier 257-dimensional reduced-kernel and rank-256 gauge graph claims. It concerns the literal metric and both hooks on the matched lower-spinor frame, with the radical set to zero at a nonzero null momentum.

## The coordinate correction

The raw hook bundle labels the free spatial slot of (H_{alpha}{}^a) by its lower spinor. The Eq. (25) metric fixture labels the same slot before applying charge conjugation. The former calculation equated those two labels. The verified transport applies (C^{-1}) on the metric input slot only; the derivative label is already raw. All 320 resulting sparse metric columns agree with a direct reconstruction from (-Gamma_a C^{-1}) and the gamma-traceless frame basis. No hook, Clifford bracket or matter coefficient was relabeled.

In the next boost block (H_{-1}), there are 144 frame coordinates and 2,304 formal first-derivative registers. Taking the Lorentz trace of the literal metric cancels the entire (H) output and gives (-22) times the scale variable in the phase-stripped convention. This isolates the scale exactly before imposing the remaining metric rows. The [formal register replay](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/null-next-frame-hook-raw-pilot-typed-20261119.json) has hook rank 2,019, joint metric/hook rank 2,065 (including scale), and formal nullity 240.

## The actual common-field kernel is zero

Formal registers must be derivatives of a single field. Represent the sixteen active derivatives on the exact 256-dimensional Fock module. The signed Clifford tag and occupation parity split the 36,864 field columns into sixteen blocks of 2,304 columns. The split is checked on each row term. The reduced system has 2,810 nonzero metric and hook templates after isolating the scale.

In every block the sparse solve selects 2,304 original readout/Fock rows with a nonzero determinant modulo (65,537), where (i) maps to (256). The independent replay reconstructs all sixteen square matrices from the literal operands and computes each modular determinant again after removing its Gaussian phases. The only denominators in the metric input are powers of two, so these minors prove full column rank over (mathbf Q(i)). Together they prove a zero common-field kernel, not just a decrease in the dimension of formal registers.

A second proof uses the Clifford anticommutators directly. The [first prolongation](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/null-next-frame-clifford-first-typed-20261119.json) permits none of the 144 zeroth-order frame coordinates in its projection. This gives zero frame on any module carrying the specified active derivatives, without a characteristic-zero reconstruction of a larger basis.

The [independent rank receipt](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/next-frame-fock-replay-typed-20261119.json) contains all sixteen determinants. The [staged operand metadata](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/next-frame-fock-input-typed-20261119.json) pins the source bytes.

## Consequence for the ordinary gauge target

The previous exact hook identities eliminate (H_{-3}), and the trace eliminates the scale. The higher reduced blocks (H_{+1},H_{+3}) cannot contribute to the strict three-form and gravitino, by the weights of the strict operators. Therefore the strict reduced matter gauge image of a source shift with literal metric and both hooks zero is exactly **zero**. The ordinary independent matter gauge target has dimension ((45+32)cdot256=19,712) on this minimal active module. Its entire image is missing. The ordinary metric gradient is separate: its known vector lift has zero strict matter potentials.

This stronger obstruction is at the nonzero null fibres and in the specified matched geometry. It is not the construction of the off-shell gauge quotient or an assertion about the 77-column source image. The invalidated rank graph artifacts remain historical and are not used by the current proof.
