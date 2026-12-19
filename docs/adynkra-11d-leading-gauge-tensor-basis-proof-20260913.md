# Complete constructive leading gauge-tensor basis

## Construction, not just a character count

The producer enumerates 723 metric-contraction graphs in the contract's
four-bilinear presentation. Every graph is a Lorentz-equivariant integral
tensor of degree lambda^2 theta^5, linear in the vector-spinor input.

For a coefficient evaluation, each vector label occurs at two or four
vertices, including the distinguished vector input when appropriate.
Two occurrences have a forced pairing. Four occurrences have exactly
three pairings. Enumerate all such pairings and route each to its graph.
Slot order at every antisymmetric-form vertex gives its permutation sign;
parallel edges supply their factorial. This evaluates the graph contraction
without enumerating all assignments to every dummy vector index.

The two theta-theta bilinears each give a factor 2 on increasing spinor
pairs. The symmetric lambda pair has factor 1 or 2 as appropriate.
All 540672 bilinear symmetry entries are checked. The XOR shortcut used
to choose potentially nonzero spinor coordinates is verified on the actual
Clifford and charge matrices rather than presumed for another basis.

## Exact independence certificate

The first 128 unstructured coefficient probes found rank 15, with only
one detected ideal direction. This did not prove the seed family incomplete.
Version 2 uses 512 probes, including controlled one- and two-charge-pair
theta configurations and repeated-index configurations.

The same 723 graph family now has rank 22. Its first three independent
columns have rank-1 lambda bilinears and hence lie in the pure-spinor ideal.
The selected 22-by-22 evaluation minor has determinant 36623 modulo 65521.
Both products with its exported inverse are checked on all 968 entries.
After selecting the 22 pivots, every entry of the remaining sampled matrix
vanishes. No extra sampled direction is hidden by the early selection limit.

The graph tensors are integral. A nonzero determinant modulo a prime
therefore proves that their characteristic-zero coefficient-evaluation
minor is nonzero. Thus these 22 tensors are independent over Q. The
separately established equivariant dimension is exactly 22, so they form
a complete ambient basis. The three selected ideal tensors are independent
and meet the ideal upper bound 3; the other 19 selected tensors therefore
form a basis of the pure-spinor quotient.

The coefficient probes are used to prove independence, not to infer a
polynomial identity from favorable evaluations. Completeness uses both the
constructed covariant tensors and the independent character upper bound.
The exported graph definitions and pivot coefficient indices make the
basis reproducible without preserving an opaque numerical fit.

## Validation

All four modes pass. Memcheck took 11.006712s, synccheck 0.547832s, normal
execution 0.371443s and replay 0.360265s. Payload SHA256:
8ca0a2d24f6bc265198e3ec4f4495e94d8ff747b6b37c35c6a6cbd3dfac7ab4e.

The maximum parallel-edge factor is 5760; at most four vector labels need
three-way pairing enumeration. Finite-field residues are accumulated in
unsigned i64 with a conservative 1e14 bound. All coefficient generation,
rank selection and inverse verification are device operations. The small
rank-selection kernel uses one cooperative thread block; the expensive
coefficient generation uses the full device grid. Host work is compilation,
orchestration, file handling and hashing.

The complete gauge-parameter basis is now present. The target tensor basis,
actual differential, source normalizations and gauge-comparison solution
remain subsequent tasks. This result is not an irreducibility theorem.
