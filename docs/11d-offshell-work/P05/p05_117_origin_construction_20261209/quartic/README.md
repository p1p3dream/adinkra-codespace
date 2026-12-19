# Shared gravitational quartic coefficient basis

Packed monomials are four sorted native labels in base 32. In characteristic zero the signed eleven SQPGATE1 quadrics and all their quadratic multiples give 5,742 pivots among 52,360 monomials. The nonpivots are a basis of the quotient. In each primitive table row the pivot coefficient is positive; divide through by it, negating all remaining terms, to express the pivot. [Independent dimension and sign checks](audit.md).

Important convention: native labels 0..15 are radical, and 16..31 active. The producer's `cov` histogram counts active slots. Reversing that array gives radical-degree order; the pivot and standard arrays are both palindromes, so the numerical arrays in [basis.json](basis.json) are unchanged. For r=0 use four labels **at least** 16. This affects no packed key, coefficient or reduction.

This is a polynomial coordinate basis for the gravitational coefficient ring, not a basis of matched fields or a full interpolated seed. No gauge or threshold result is inferred from its dimension.
