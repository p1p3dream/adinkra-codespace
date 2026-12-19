# The 36-boson repair fails with the fixed reduced arrows

**Decision:** Do not fit coefficients on the 80|80 roster. At nonzero pure time there is no graded eight-charge module containing the fixed eight boson-to-fermion arrows from the ordinary 44 bosonic gauge-quotient coordinates into all 80 ordinary fermionic coordinates, with no added fermions. This failure already occurs before testing the reciprocal arrows, Lorentz covariance, a Hessian, or dependence on other momentum components. It is stronger than failure of a chosen auxiliary representation. The [individual square tests](six-full-signed-floor-20261202.md) remain true.

## Necessary simultaneous embedding

Denote the literal maps by f_i: B → F, with dimensions 44 and 80. Gauge has been divided out; Euler equations have not been imposed. Their horizontal concatenation H has rank 80. At this time momentum the charge Gram is 4 times the identity. Over the complex numbers the graded Clifford algebra has a simple 8|8 oscillator and its parity reversal. Every finite graded module is a direct sum of those types. For either simple S, write c_i for its normalized even-to-odd arrows, including the factor of two. A component of any proposed realization gives maps X: B → S_even and Y: F → S_odd satisfying

    Y f_i = c_i X,    for all eight i.

Here X need not be any preferred inclusion. It can include a field redefinition or the section setting the algebraically eliminated bosons to their solution. Because there are no auxiliary fermions, the collection of Y maps into all simple summands must be injective on F. In particular we have not assumed the 44 ordinary bosons form a supersymmetric submodule.

Since H is onto, Y is determined by X. If N is a matrix of columns spanning ker H, the whole test is

    [c_1 X | ... | c_8 X] N = 0.

These are 2,176 scalar linear conditions on the 352 entries of X for each simple type. For the two types the solution dimensions in characteristic zero are **at most 2 and 0**, respectively. Thus no matter how many components one stacks, all maps Y are drawn from at most two independent maps to an eight-dimensional space. Their combined rank is at most 16. The required rank is 80.

## How the bound was certified

Reduce the exact signed gauge-quotient matrices over the Gaussian rationals at two primes splitting i: 1009 with i mapped to 469, and 1013 with i mapped to 45. At each prime the 80 independent columns of H give an invertible minor. One may use those pivots to define a rational kernel basis which is regular at that prime, so modular nullspace formation here does not lose a relation from characteristic zero. Each modular coefficient rank is a lower bound on its characteristic-zero rank by a nonzero minor. Both reductions give relation ranks 350 and 352. The nullities 2 and 0 are **upper bounds**, already sufficient for the contradiction; no numerical tolerance or heuristic lift is used. Extending scalars to the complex numbers preserves characteristic-zero rank.

The checker constructs both oscillators using exterior multiplication and contraction and verifies their Clifford relations. A positive control restricts a known 80|80 oscillator sum (five of each type) to 44 input bosons, keeping all fermions. The same rank test returns five component maps of each type modulo the control prime, consistent with its known rank-80 embedding. The fixed-arrow output was reproduced byte for byte. [Checker](../../../scripts/offshell11/p05_six_full_signed_clifford_embedding.py) and [receipt](six-full-signed-clifford-embedding-20261202.json).

## Review and replay

Independent proof and source inspection upheld the necessity of the regular bosonic section, the two graded simple types, the modular kernel-base-change argument and the rank bound, conditional on the archived arrows and reported ranks. The reviewer did not rerun the numerical check. Following review, the checker now requires the positive control to return exactly five maps of each type and the rank bound 80; merely returning at least five no longer passes. The hardened local replay matched the existing receipt byte for byte (SHA-256 `c7e979beba7c55085703ea650fa4c63462ec471b2b6da5f87830467f3b7c7de1`). This review is of the fixed-arrow pure-time test, not the separate analytic rigidity extension.

## What can change the result?

A proposed completion must break a premise of Y f_i = c_i X with injective stacked Y. An additional fermionic sector can do that: the full arrow on the bosonic section then has a new fermionic component, even when the projected ordinary transformation is unchanged. An explicitly different local reduced transformation or gauge resolution could do so as well, but must still recover the physical arrows and gauges. Merely rotating the 36 bosonic auxiliaries or tuning their action cannot. The calculation is neither a no-go for the full signed physical wave space nor a bound of 64 on the number of extra fermions; the rank deficit in this test is not a count of auxiliary fields.

[Follow-up](six-first-order-wave-rigidity-20261202.md): changing only regular analytic reduced arrows does not evade this test if the same wave transformations and ordinary gauges must be preserved on the entire untilted slice.
