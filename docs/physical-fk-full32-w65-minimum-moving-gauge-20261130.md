# Minimum Lorentz raw field character for a W65 moving gauge

30 November 2026.

The [original fixed raw presentation](physical-fk-full32-lorentz-boost-gates-20261129.md) does not carry a finite Lorentz representation in even parity. Its exact \(B_5\) expansion has coefficient \(-1\) on doubled highest weights \((6,6,0,0,0)\), \((4,4,2,0,0)\), and \((2,2,2,2,2)\); the odd expansion is nonnegative. A [previous repair](physical-fk-full32-w65-moving-gauge-character-completion-20261129.md) attained timelike auxiliary gauge ranks \(19{,}282\mid32\) by insisting that the gauge image at rest itself have the restriction character of a Lorentz representation. That is unnecessary for a moving gauge image.

Retaining the intrinsic old raw Lorentz field summands and the W65 timelike quotient, but allowing the auxiliary gauge image at rest to be any little-group module, the exact minima are:

| Sector | Auxiliary gauge | All timelike gauge | Total raw fields | Timelike quotient |
|---|---:|---:|---:|---:|
| Even | \(17{,}873\) | \(17{,}929\) | \(2{,}147{,}849\) | \(2{,}129{,}920\) |
| Odd | \(32\) | \(64\) | \(2{,}129{,}984\) | \(2{,}129{,}920\) |

This saves \(1{,}409\) even raw fields and gauge directions relative to the earlier repair. The minimizing even raw auxiliary character is obtained by removing one \(B_5\) irrep of weight \((2,2,2,2,0)\) (dimension \(330\)) and one of weight \((4,4,0,0,0)\) (dimension \(1{,}144\)), and adding one of weight \((4,0,0,0,0)\) (dimension \(65\)) to that repair. The three changes affect auxiliary fields only, not the embedded old summands. The odd minimizer is unchanged.

## Exact upper and lower bounds

Let \(C\) be the W65 auxiliary quotient as a \(D_5\) character, obtained by subtracting the old quotient. If \(x_\lambda\) is the number of copies of a \(B_5\) raw auxiliary irrep, then the necessary and sufficient character test for some gauge image is
\[
 \sum_\lambda B_{\mu\lambda}x_\lambda\ge C_\mu,\qquad x_\lambda\in\mathbb Z_{\ge0}.
\]
Here \(B_{\mu\lambda}\) is the restriction multiplicity from the orthogonal interlacing rule ([Goodman and Wallach, Theorem 8.1.3](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/goodwallx.pdf#page=387)). The code groups the two signs of a nonzero last \(D_5\) coordinate because both restrictions and the W65 target give them the same multiplicity. The dimensions of the grouped rows include both irreducibles where appropriate. The residual gauge character is the left side minus \(C_\mu\), and the raw objective is \(\sum_\lambda \dim V_\lambda x_\lambda\). In each parity the quotient dimension is fixed, so minimizing that objective also minimizes the gauge rank.

The earlier feasible raw presentation provides a dimension cap. Any irrep above the cap is impossible in a minimizing solution; enumeration in nonnegative Dynkin coordinates is complete because the positive-root Weyl dimension factors are monotone there. An irrep with no required type can be deleted without hurting a cover. An irrep whose absent-target components alone cost more than the entire available gauge budget cannot occur below the cap. This gives \(51\) even and \(25\) odd possible columns after pruning.

The exact checker verifies the displayed integral covers and nonnegative integer dual prices \(y_\mu\) on the target types. In each parity it verifies every retained column inequality
\[
 \sum_\mu B_{\mu\lambda}y_\mu\le\dim V_\lambda .
\]
Consequently \(\sum_\mu C_\mu y_\mu\) is a lower bound for every feasible cover below the cap, even in the fractional relaxation. It is \(2{,}147{,}618\) even and \(2{,}129{,}632\) odd, exactly the auxiliary raw dimensions of the integral covers. No floating-point optimizer or solver status is needed to verify the minimum. The receipt records the complete minimizing characters, residual gauge types and dual prices.

## Real nonnull gauge, and the remaining obstruction

The new residual characters are invariant under the opposite-momentum normalizer: all opposite \(D_5\) pairs have equal multiplicities. The [real projector construction](physical-fk-full32-w65-real-moving-gauge-and-kinetic-20261129.md) applies to these residuals one real isotypic space at a time. Its proof only requires the multiplicity selection to be invariant under the compact stabilizer and this normalizer; it does not require that the selected rest gauge module extend to a fixed Lorentz submodule. Transport to the unit quadric and even homogenization provide a real polynomial moving gauge with these ranks for nonzero \(q\). This is an existence argument for the gauge, not a computation of a dense generator.

The minimum repaired even gauge has rank \(17{,}929\), still far below the \(1{,}064{,}960\) required by the constant-return boost identity. At this minimum, a varying raw return must supply a projected two-charge derivative rank sum of at least \(1{,}047{,}031\) at a detecting pair. The character minimum neither supplies those derivatives nor changes the [no-lift result for the exact fixed uniform line with a homogeneous gauge](physical-fk-full32-w65-fixed-line-homogeneous-gauge-obstruction-20261129.md). No Lorentz supercharge, all-momentum Ward identity, null gauge rank, or physical null spectrum is claimed.

[Exact receipt](../results/component_euler_action_signature_20261129/full32-w65-minimum-moving-gauge-exact.json) and [integer verifier](../scripts/fk/seal_component_full32_w65_minimum_moving_gauge.py).
