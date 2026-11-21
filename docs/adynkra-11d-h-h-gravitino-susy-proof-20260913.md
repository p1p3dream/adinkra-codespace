# Complete h,h,psi cubic Ward result

The declared 44 x 44 x 128 x 32 basis has 7,929,856 complex rows.
Every row satisfies 4R=3E8 with the previously fixed covariant
Rarita-Schwinger action coefficient 1 and Einstein-Hilbert coefficient
-1/2. No relative coefficient is fitted in this producer.

All 7,929,856 independent DP4A checks agree with the tensor-core products.
The Einstein cubic third-leg diffeomorphism check has zero residuals.
Both rebuilt Rarita-Schwinger matrices pass their gauge-leg guards.
Omitting the RS contribution changes 131,072 rows, so the test is not a
zero-input identity. Maximum R and E8 components are 252 and 336; maximum
packed transformation, vertex-contraction and bosonic-variation components
are 6, 24 and 16. All arithmetic stays within the guarded integer widths.

Memcheck, synccheck, ordinary execution and replay agree on payload
8f8e95de11d40f95e38904537c981c73a8d5b6334ba5691b5a291c1f83b1ad53.
Normal execution is 0.331 seconds and replay is 0.341 seconds. These times
exclude compilation, transfer, proof writing and receipt verification.

The compact payload exports all packed contraction factors and the sparse
Einstein cubic supports needed to replay the full test. The full declared
basis is evaluated, not sampled. Extension beyond the bound momentum
frame uses the existing covariant complex-null orbit argument.

The remaining three-fermion cubic sector is separate. This result does
not supply nonlinear supersymmetry transformations, a full off-shell/BV
identity, an auxiliary-field construction or irreducibility. The tested
Einstein and RS interactions are established supergravity terms.
