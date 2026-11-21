# Exact convention-completed source Clifford join

## What is fixed and what remains interpretive

The gamma construction follows the tensor products and coordinate exchange
in Appendix A of Ben-Shahar and Guillen, arXiv:2305.19898.
https://arxiv.org/pdf/2305.19898

Two convention completions are required to obtain the stated Lorentzian
Clifford algebra: distinguish upper and lower 10D time matrices in the
block construction, and transform the charge matrix by the same spinor
basis permutation R as the gamma bilinears. The displayed charge matrix
cannot simply be kept numerically unchanged after rotating the bilinears.

Version 1 tested an unchanged charge matrix after the gamma rotation and
stopped at its algebra guard, with no valid superfield result. Version 2
retains all four choices as explicit controls. Only the consistently
rotated charge and correct upper/lower time interpretation passes. This is
a convention-completed realization, not a claim that the printed numerical
charge matrix was reproduced literally in both different spinor bases.
No attribution of an authorial error is needed or made.

## Exact results

All 123904 Clifford coefficient checks pass in the consistent realization.
The other three choices have respectively 1376, 1792 and 608 nonzero
residuals. The deliberate convention controls do not count as production
coefficient failures. All gamma bilinears are symmetric and every real
Clifford generator is a signed permutation.

GPU averaging of 32 matrix-unit seeds over ten Clifford involutions
produces a nonzero integral intertwiner T. All 11264 coefficient equations
for all eleven generators are verified. No spatial-axis reflection is
needed. Its entries are 0,+1,-1, and the complete Gram and charge checks give

    T^T T = 16 I,    T^T J_rot T = 16 C.

Thus B=T/4 is an exact rational orthogonal, charge-preserving basis map.
Its inverse is B^T. Nonzero Gram scale proves invertibility, rather than
assuming a nonzero intertwiner has full rank. No numerical eigensolver or
floating-point fit is used. The first successful seed is numbered 1.

All four modes agree in result and payload:

    601fa0a4d2eb44778e211d8485b48654f18f5ce748e2f6e9984fe992ac76b01f

Normal execution was 0.2398 seconds. The payload exports T and every
constructed gamma matrix. The matrix-unit averaging is a finite device
calculation, not a search over momentum grades or parent representations.

## Boundary

This proves an invertible Clifford/charge convention map for the consistent
realization. It does not fix the component-field phases, the source's
upper/lower spinor shorthand in all higher-rank expressions, or the global
source normalization. The latter must be checked against the superfield
recursions and component supersymmetry maps. In particular gamma-two
bilinears must not be assigned their sign by analogy with gamma-one.
The original normalized superfield comparison and irreducibility remain
open. The failed version-1 artifacts are retained as diagnostic history.
