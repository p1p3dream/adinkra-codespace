# Carrying a positive-order test forward without recomputing the physical row

Fix the same source basis, operator, physical wave and absolute normalization. Suppose a physical calculation started on the 87-row ledger and returns the restricted equation q·t = r, where x = x0 + Zt. Later order-zero rows may have reduced this family to x = y0 + Wu. If F denotes the free-column indices of the first ledger, the old homogeneous basis in those columns is the identity, so t = (y0 − x0)_F + W_F u. The same physical equation on the smaller family is

    (q W_F) u = r − q·(y0 − x0)_F.

There is no need to rerun the physical contractions. This transports a restriction; it does not recover the physical row away from the original affine family. If the transported left side is identically zero with nonzero right side, there is an exact obstruction on the restricted family. A nonzero left side alone is only another constraint.

The accompanying checker verifies identical source coordinates, inherited rows, and the exact affine and homogeneous inclusion identities before transport. Regression: the literal singleton 85 row was restricted first to the 83-row ledger and then transported to the 87-row ledger. All 38 new coefficients and the offset agreed exactly with an independent direct evaluation. No positive-order coefficient was used or inferred in this check.
