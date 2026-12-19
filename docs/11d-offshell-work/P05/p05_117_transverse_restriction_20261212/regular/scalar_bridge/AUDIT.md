# Reproducing the scalar comparison

Use `sh check.sh` in this directory. No external crates, native physical matrices or GPU jobs. The scripts verify the manifest hashes, then compile the three exact checks with overflow traps and require byte agreement with the logs.

## Direct Weyl calculation

[bridge.rs](bridge.rs) constructs the 17 exterior powers of a half-spinor by including each of its sixteen weights at most once. It extracts D5 highest multiplicities with the positive-root denominator and checks each dimension. D5 highest weights w and their last-sign conjugates are grouped. Doubling all coordinates makes the half-integral weights integral.

Let D=(8,6,4,2,0) and B=(9,7,5,3,1) denote doubled Weyl shifts. The B5 Weyl numerator of S times a D5 character is obtained by multiplying the D5 alternating numerator by S and the five short-root factors. In doubled coordinates those factors have terms at ±1 with opposite signs. The product of S and the five factors is D5 invariant. For each weight x of this product and candidate w, fold x+w+D by **even signed permutations** to the positive strict B5 chamber. The sign is permutation parity. Equal absolute coordinates and zero coordinates cannot contribute to a regular B5 target. An odd number of negative entries cannot reach that chamber through D5. Subtract B after folding. For sign-conjugate packages include both input weights. A signed Weyl dimension sum checks every column, including the negative terms.

Every resulting B5 coefficient is linear in the package multiplicities. Rows with no negative input require no inequality, leaving 99 distinct inequalities. Testing each vector and its capacity complement checks both terms without demanding an equivariant splitting. Character feasibility alone does not construct a local lattice.

## Independent inverse branching

[audit.rs](audit.rs) enumerates 65536 bit masks and extracts dominant D5 coefficients by explicit signed permutations of D. It computes tensor products in D5 alone by shifted weight addition. The D5 wall test allows a single zero, unlike the direct B5 test. It then inverts B5 to D5 restriction by triangular subtraction, not by multiplying by short roots.

For doubled dominant B5 weight a the D5 constituents are multiplicity one:

    a₁ ≥ w₁ ≥ a₂ ≥ w₂ ≥ a₃ ≥ w₃ ≥ a₄ ≥ w₄ ≥ a₅ ≥ |w₅|,

in steps of two. The largest lexicographic term is a itself. Remove its entire interlacing family, allowing negative coefficients, and repeat. A planted family starting with (11,3,1,1,1) reconstructs exactly. Removing the two endpoints (11,1,1,1,±1) forces coefficient −1 at (11,1,1,1,1). The separate recursion tests the full inventory box, including complements. [Output](audit.log) agrees on package capacities, the 215 distinct full types, 659 one-sided lifts, and only two two-sided lifts. Neither program counts choices of basis within a multiplicity space. The mark-only screen in bridge.log is ancillary.

## Distinct hypotheses

The two calculations assume the ordinary scalar with its original rotations and 32 left charges. The [selected geometric types](../../../p05_full32_standalone_117_irreducible_wave_carrier-20261205.md) are external input only to the identification with the earlier label, not to the enumeration. In particular a mixed-order operator from an older search is not used. The [order-eight extension proof](POLE.md) uses the PBW lattice on the unconstrained scalar, not the field quotient of the [pure-spinor complex](../strict_parent/README.md). The upper bound uses regular boosts after normalization, not the false assertion that every diagonalizing basis at the generic point is integral.
