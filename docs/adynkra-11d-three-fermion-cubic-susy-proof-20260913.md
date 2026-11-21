# Complete three-fermion cubic supersymmetry result

All 67,108,864 complex rows of the declared contract vanish with the
previously fixed Einstein, Rarita-Schwinger and Pauli normalizations.
The full three 128-state physical gravitino bases and all 32 constant
supersymmetry parameters are used. No coefficient is fitted in this test.

The three cyclic contributions factor through all 66 symmetric metric and
165 three-form coordinates. The RS matrix includes the trace contribution
from the vielbein determinant, as required for an unrestricted metric
argument. The Pauli matrix uses the same rank-six and rank-two structures
and relative factor fixed by the earlier gauge and supersymmetry sectors.
The bound BF array supplies every bosonic supersymmetry variation.

The intermediate coefficient contractions have 11,354,112 independent
DP4A comparisons, and the three final contractions have 201,326,592.
Every comparison agrees with the exact int8/int32 tensor-core products.
A total of 4,547,904 rows have at least one nonzero cyclic contribution.
Their vanishing is cancellation, not zero input.

Maximum coefficient magnitudes are N=160, T=512, BF=16 and cyclic term=896.
N and T are represented as two signed radix-128 limbs. Values above 16383
are rejected before packing. Physical spinors are guarded at 8 and BF at
16. Complex contraction bounds are respectively
2*352*16383*8 and 2*232*16383*16, within signed 32 bits; the sum of the three
latter bounds is also within signed 32 bits. Independent DP4A accumulators
and recombination use the same conservative bounds. No floating-point
arithmetic, approximate-zero tolerance or sampled final rows are used.

Memcheck, synccheck, ordinary execution and replay agree on payload
5e819e5147aaea1144c6659efe448be894a1a5f87af02477d872ed77786683d6.
Ordinary execution is 0.455 seconds and replay is 0.455 seconds. Memcheck
takes 13.412 seconds. Those executable timings exclude compilation,
transfers, proof writing and receipt verification.

The compact payload exports the three field-contraction tensors and BF
factors. Together with the bound producers and physical inputs, these
specify the complete Ward calculation. This is the fourth and final
field-content sector in the declared on-shell constant-parameter cubic
test: A,A,psi; h,A,psi; h,h,psi; and psi,psi,psi.

The result is a benchmark of established 11D supergravity interactions.
It does not supply an off-shell Noether identity, nonlinear supersymmetry
transformations, quartic completion, an auxiliary-field formulation,
a complete BV master action or irreducibility.
