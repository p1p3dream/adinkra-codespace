# The whole cubic scalar envelope fails the simple-wave determinant test

The depth-six witness is real progress on the missing *filtration degree*. It does not make the whole cubic envelope a viable bare scalar presentation. On its saturated normal trait every generically invertible opposite-Ward kinetic has determinant order divisible by **65,536 in s**. Exactly 256 simple elementary zeros in the physical normal parameter delta=s^4, with all other factors units, would require order **1,024 in s**. This tests multiplicities of zeros, not just kernel dimension.

## Computation

The cumulative even/odd panel ranks by degree 0 to 7 are 1,16,121,576,681,696,697,697. Through degree three the Gram ranks modulo 101 reach the row bounds; the higher ranks use the [exact cubic panel witnesses](p05_full32_scalar_cubic_envelope-20261203.md). Subtract the preceding rank of the same parity. The layer sizes in units of 65,536 are

    1, 16, 120, 560, 560, 120, 16, 1.

The unit follows from the XOR reduction, not a dimension estimate: the regular active Clifford coefficient module has 65,536 equivalent XOR labels, passes to one 256-dimensional simple by dividing by the regular multiplicity 256, then restores the free active left vector of size 256. Opposite reversion and real conjugation preserve radical degree. Let N be the full generic dimension and W the sum of the radical degrees over a filtration-adapted basis. Then N=1,394 times 65,536 and W=4,879 times 65,536.

In the constant normalized timelike frame, compare a general Ward form with an invertible constant reference Ward pairing. Their ratio commutes with all 32 normalized charges, so over the ramified complex fraction field it is the identity on the 65,536-dimensional simple times a multiplicity matrix M(s). This even ratio works also on parity-reversed copies when the parity signs are included in the reference. We need no decomposition of M, no assumption of symmetry beyond opposite Ward, and no assumption that its entries descend separately to delta. Its determinant contributes 65,536 times an integer valuation. The raw Berezin transport supplies s^32 to each of the N paired axes. Passing to primitive bases divides each side by s^(2W) in determinant. Thus

    ord_s det K = 32N - 4W + 65,536 ord_s det M(s).

The constant offset is 1,644,429,312, a multiple of 65,536. No choice of M changes the incompatible residue. The exclusion applies to this bare saturated lattice and the stated simple-wave target; cases with generic gauge or higher elementary zeros require different reasoning.

## A cheap test for a selected carrier before fitting its kinetic

Do **not** transplant the whole envelope's layer counts to a selected subspace. Instead let d_r be its actual layer dimensions, counted over both field parities. Under the same normal transport and an opposite lattice of equal depths, each d_r is divisible by 256 because the active Clifford action preserves degree. Write h=sum r(d_r/256). Since N is a multiple of 65,536 for a nonnull 32-charge carrier, the same determinant formula requires

    h = 63 modulo 64

to have exactly the simple ordinary target above. Failure excludes that bare selection without fitting any coefficients. Passing is necessary only. This same calculation vetoes every complete complement-paired envelope admitting the independent XOR-panel decomposition: every d_r there is already divisible by 65,536, hence h is zero modulo 64. It does not veto arbitrary selections, differently paired lattices, or an actual gauge resolution.

[Checker](../../../scripts/offshell11/p05_full32_scalar_cubic_index.py) and [receipt](p05_full32_scalar_cubic_index-20261203.json), SHA-256 ec07b632d4fe45f4c8f45bdaa086be6c0203368f8a180697d5be906a4fe151ea.
