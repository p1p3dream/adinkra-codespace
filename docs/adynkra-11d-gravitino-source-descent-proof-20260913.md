# Exact gravitino gauge-homotopy tensor

The six tensors in the contract reproduce every saved HF coefficient.
This check uses no momentum slice, gamma-trace restriction or fitted
polarization. It identifies an already certified differential block.

In the contract's tensor order, the raw coefficients are

    (-729/8, 27/2, 27/2, 81/8, 27/8, 0).

The physical zero-momentum F4-to-spinor-ghost arrow is L=-HF_raw/108,
so its coefficients are

    (27/32, -1/8, -1/8, -3/32, -1/32, 0).

The factor 108 includes the existing common-numerator factor 4 divided
by 432 in D=-H. It is not a new rescaling of the gravitino or its gauge
parameter. The six-gamma channel vanishes, but the contracted five-form
bilinear channel does not. Omitting the latter would change the arrow.

## Device validation

All 5947392 coefficients agree. The bilinear construction checks 278784
symmetric entries and finds at most 32 supported bilinears per charge
pair. The maximum tensor entry is 28 and maximum raw HF entry is 108.
The independently accumulated six-by-six Gram matrix is diagonal with
nonzero diagonal, so the rational projection is uniquely determined in
this six-dimensional tensor ansatz. The wrong-sign control has 78048
nonzero residuals.

All four modes pass: memcheck 0.761988s, synccheck 0.334525s, normal
0.238681s, replay 0.242407s. Payload SHA256:
103959eeac23a18a95d880952b698875367ee24543803cc676963dd80f08b10c.
All coefficient and fitting arithmetic is on the GPU. Host operations
are compilation, input/output, hashing and receipt checking.

## Arithmetic bounds

There are fewer than six million output entries. Before projection, the
producer guards |HF|<=256 and each |T_j|<=1024. With charge-pair weight at
most 2, every Gram sum is bounded by 1.3e13 and every projection by 3.2e12,
within signed 64-bit range. Fitting uses separate scalar fractions, not
large determinants. Reduced numerators are required to be <=1e9 and each
denominator and the final common denominator <=1e6. In the lcm update,
the two factors are each <=1e6, so the intermediate fits signed 64-bit.
The residual sum is bounded by 6.2e18 under these conservative guards,
still below the signed 64-bit limit. Actual fitted values are much smaller.

The fit does not constitute the full lambda^3 theta^4 representative.
It provides the previously unexpressed spinor-gauge path needed to
assemble that finite circuit. Published source normalization and scalar-U
irreducibility remain separate.
