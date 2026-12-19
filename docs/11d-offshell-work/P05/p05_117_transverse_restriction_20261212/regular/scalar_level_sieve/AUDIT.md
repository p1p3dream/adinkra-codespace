# Filter and arrow controls

## Why the harmonic test is exhaustive

Use the permutation action on square-free monomials. In degree j let U add one unused variable in all ways and T be its transpose. Counting add/remove orders gives TU−UT=(16−2j)I. Thus U is injective below degree eight by the norm identity, and the kernel of T in degree j≤8 has dimension binom(16,j)−binom(16,j−1). These kernels are the Dⱼ. Iterating U gives j+1 nonzero invariant summands up to degree j. They are absolutely irreducible and inequivalent: the commutant dimension is j+1, counting intersection sizes of pairs of j-subsets. Over characteristic zero any further splitting or repetition would strictly increase that dimension.

The disjoint difference product is a nonzero element of Dⱼ. On slice s it is nonzero somewhere precisely for j≤min(s,16−s). This proves the harmonic inventory by dimension, since complementary subset permutation representations are isomorphic. On the three-negative slice degree ≤j is the sum up to j: sign and negative-indicator monomials have the same filtration. Multiplication by one coordinate can raise the filtration by at most one; self-adjointness in the uniform evaluation inner product also bounds the downward shift by one.

In the filtered polynomial span, Dⱼ times H^k, H=Σ zᵢ, first occurs in degree j+k up to the number of supporting slices. Indeed the top square-free parts are U^k Dⱼ. The norm recursion gives T U^k v = k(17−2j−k) U^(k−1)v on Dⱼ; these strings span the full sign cube by dimensions. Restricting to any union, evaluation of the H powers on supporting slices is a Vandermonde system. Later powers reduce by the monic root polynomial. Homogenizing with t makes every reduction integral; subtraction of a lower term carries the corresponding nonnegative t power. This proves the integral basis, not just a generic dimension count.

## Implementations

[cuts.rs](cuts.rs) computes all layers on the union and on the constraints separately, subtracts, and checks the result against the four strings, including all 1120 basis elements per active coefficient. It enumerates all 256 masks and checks the wave condition and degree spread. [check_arrows.rs](check_arrows.rs) instead evaluates the signed difference products on the 560 three-negative points and checks complement, both directions of each neighbor pairing and absence of farther components. The nonzero adjacent matrix elements are 728, 768, 512. The second implementation forms every surviving root product at H=10 and tests both possible valuation shifts for each adjacent arrow. The upstream [independent dual certificate](../scalar_constrained_117/AUDIT.md) for mask 100 and the [direct quotient](../scalar_null_117/AUDIT.md) check both a surviving and a failing case without this four-string argument.

Run ./check.sh for hashes and exact comparisons. There is no evaluation of archived physical rows.
