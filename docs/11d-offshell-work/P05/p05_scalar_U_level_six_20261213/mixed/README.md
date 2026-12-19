# The scalar with one generic symmetry type: a wave versus a kinetic kernel

Work linearly, in characteristic zero after complexification. U is the full unconstrained scalar. Take an even surjection, regular near both opposite nonzero-null points, preserving the geometric supercharges and Lorentz transformations. Keep the actual quotient lattice, not a submodule isomorphic at generic momentum. Initially assume a torsion-free quotient over the normal DVR. No freeness at the momentum origin or bound on gauge reducibility is used.

**Two distinct results.**

1. There is a mixed-level scalar gauge image whose quotient has one generic 120 as its right multiplicity. It is absolutely simple for the generic combined action of the charges and connected little group. Its null fibre contains exactly one correctly graded ordinary active simple with trivial radical action. See [the construction](MIXED.md). This is not the assertion that this is the kernel of an acceptable kinetic operator.
2. **No literal scalar quotient supported on just one of the 15 generic types up to conjugation can have exactly the ordinary 256 as the kernel of a regular rotation-invariant opposite Ward kinetic.** This includes moving multiplicity lines and both copies of a repeated type. In particular it rules out the example as a one-wave action, even allowing higher orders of vanishing.

The second test does not assume nondegenerate auxiliary equations, a first derivative of the kinetic, or a generic choice of kinetic scalar. It uses an actual pairing of the field quotients, not a bare map to an independent equation term. It does not exclude a generically reducible nonsplit gauge quotient, a constrained source, additional fields, or a different on-shell equivalence. It does not establish full off-shell irreducibility.

## Necessary conditions

Let A be the dimension-256 active Clifford simple with Spin(9) character 44+84+128. Use doubled orthogonal weights throughout. In the [scalar order](../../p05_117_transverse_restriction_20261212/regular/scalar_bridge/README.md) the non-null module is End(S), where S is the 65536-dimensional Clifford simple, realized on the exterior algebra of the positive 16. Thus the generic quotient has form S tensor N. At the transverse Spin(9), S restricts to A tensor A, from the active and normalized radical Clifford factors. The torus character is unchanged on specialization by freeness. After removing the active matrix factor the null character is A tensor N restricted to Spin(9). An ordinary active submodule requires a transverse singlet here. Hence N must have a constituent restricting to one of 44,84,128. This is necessary only.

Put I equal to the ideal of the sixteen null radical labels and let j be the smaller of a pair of complementary Fock degrees. Every one of the 15 generic types occurs in just one such pair, allowing the middle singleton. For a quotient supported there,

    I^(d+1) F₀ = 0,     d = j + [j ≠ 8].

Indeed it factors through the saturated projection onto the whole pair: inclusion of generic kernels gives inclusion of their intersections with U. This holds even for nonconstant lines. Use the [signed slice coordinates](../../p05_117_transverse_restriction_20261212/regular/scalar_null_117/README.md). On a j-negative slice every point has a characteristic polynomial of degree j in the signs, by prescribing all its negative entries. Symmetrize and antisymmetrize under complement; the linear sign sum separates the two slices, raising the bound to j+1. More explicitly take the parity-j part of the indicators, adding a fixed multiple of the other part times H if needed; interpolation in H isolates the slice and its complement at degree j+1. At j=8 only the single-slice bound is needed. Decompose by complement parity before rehomogenizing. A word longer than d reduces to words shorter by positive even differences, hence lands in δ times the lattice. Invertible active factors do not change the I-power span. These arguments are on the full pair before taking any further quotient.

For clarity the two-slice interpolation uses the polynomial (H + c)/(2c) times the full indicator, c=16−2j. It is the prescribed delta function on the j-slice and zero on its complement. Splitting that polynomial into its complement parities does not raise its degree.

Now let w be the largest doubled first coordinate of N. The field contains the transverse weight with first coordinate 8+w: the two active characters contribute 4 each. All such weights and their opposites survive in the actual null fibre. But F₀/I^s F₀ is a quotient of the first s radical layers of the scalar. These are

    End(A) tensor Λ^k(16),  0 ≤ k < s.

Their first coordinates are at most 8+k in absolute value. The entire extremal spaces thus lie in I^w, on both momentum signs. By rotation invariance a weight can pair only with its opposite in a common transverse frame. Moving w radical factors through a Ward pairing supplies another w on the other side, irrespective of the graded signs. Consequently

    2w > d   implies that every extremal vector is in the kinetic kernel.

These weights exceed 4, so none belongs to the ordinary wave. A genuinely covariant quotient uses the same support at the opposite point. This argument remains valid with the opposite identification pulled back, since that transport preserves the radical span.

| Multiplicity dimension per geometric type | Earliest Fock level | Transverse match | 2w | d |
|---:|---:|---:|---:|---:|
|120|2|84|4|3|
|560|3|128|6|4|
|770|4|44|8|5|
|3696 (5,3,1,1,±1)|5|128|10|6|
|4312|6|84|12|7|
|8085|8|84|12|8|
|2640|7|128|14|8|
|660|8|44|16|8|

The other seven lack the required transverse match. This is the entire list, not a selection by Casimir value. See sieve.log and independent.log. The conclusion uses the action of all 32 charges modulo gauge without imposing the equations. If the field module has trait torsion, its image in the fibre is killed by any regular pairing into the ground ring. For the conclusion about extremal weights apply the same argument to the torsion-free quotient and lift those weights; for the no-match cases exclude waves made entirely of field torsion, for instance by requiring a nonsingular first normal. No assertion about arbitrary derived cohomology follows.

## Beyond a single type

For an inventory of several types, take the union Y of their Fock levels, including complements. The [harmonic strings](../../p05_117_transverse_restriction_20261212/regular/scalar_level_sieve/AUDIT.md) give

    d = max over i with n_i>0 of i+n_i−1,
    n_i = number of s in Y with i ≤ s ≤ 16−i.

Indeed a harmonic of degree i can be multiplied by the sign sum to powers 0 through n_i−1 by Vandermonde interpolation on the supporting slices. Equivalently maximize over occupied lower endpoints. The same weight inequality is necessary. In addition I^k on one side pairs to zero against I^(d+1−k) on the other. The rank divided by 65536 is at most the sum of the two low-layer binomial counts, minimized at the balanced cut. A one-wave kernel has dimension only 256, so the integer bound cannot be even one unit below dim N.

Among 165887 nonempty conjugation-matched inventories, 165696 have a transverse match, 35422 also pass the extremal test, and 16750 pass the size bound as well. The smallest remaining dimension of N is 152. This counts inventories, not subspaces, and passing is not existence. This calculation does not replace the distinct stationary-action or origin tests.
