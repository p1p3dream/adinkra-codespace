# Complete four-form tensor bases

The candidate gauge and target spaces are the equivariant maps from
Exterior^4(V) into Sym^2(S) tensor Exterior^6(S) and Sym^3(S) tensor
Exterior^5(S), respectively. The sealed inventory gives ambient dimensions
10 and 32, with pure-spinor ideal dimensions 1 and 11.

The five-vertex contraction construction is specified by the bound contract.
It enumerates 1414 gauge graphs and 3915 target graphs. All 35 distributions
of four external form slots are allowed. Last-bilinear ranks through eleven
also include the epsilon-dual channels in this Clifford realization; no
catalog-completeness assumption is needed beyond the dimension argument.

At 1024 exact coefficient samples, the GPU finds a 10-by-10 gauge minor
with determinant 40094 modulo 65521 and a 32-by-32 target minor with
determinant 20702 modulo 65521. Their two-sided inverse checks number 200
and 2048, with no residuals. The ambient elimination ranks match the exact
character upper bounds. Therefore these are full characteristic-zero bases,
not merely sample ranks. The first 1 and 11 selected columns contain the
explicit pure-spinor quadratic factor; their independence and the ideal
upper bounds establish complete ideal bases. Quotient dimensions are 9
and 21. Elimination tail checks give no additional nonzero sampled rows.

Coefficients use signed integer accumulation. A conservative per-graph
accumulation bound, even allowing 3^11 matchings and 32^3 mask combinations,
is below 7.3e17 for the gauge family and 3.7e17 for the target, inside i64.
The actual coefficient guard requires absolute values below 1e16 before
modular conversion. Maximum graph factorials are 17280 and 86400.
Every signed raw coefficient, compact residue table, graph, sample, minor
and inverse is exported. No numerical floating-point rank decisions occur.

The prior independent partition catalog is reused directly, rather than
the optimization-sensitive inline decoder. A separate source-polynomial
fold audit expands arbitrary-lambda integer coefficients and reconstructs
the earlier pure-spinor evaluations. All 7260 shape entries agree (488 valid
query rows plus zero invalid rows); changing one actual coefficient produces
exactly one mismatch. This validates the new source evaluator's polynomial
normalization. It is not a second independent replay of these basis minors.

All three families require memory checking, synchronization checking,
normal execution and replay with identical payload hashes. The basis
payloads are 166f9841d59411273bc23ef35965993e3efa3324c99392de312e95c220413a3e
(gauge) and f0fb9d7cbf9929c339200c935eb22d945ddb80c3c58a29bc3ca245ce5a5f247b
(target). The fold audit payload is
96e24a338578b032b853b9cc270d7d8786e80cb0b84924f77baa85c4191a1ee5.
Consult the bound stage reports for timings and validation completion.

These bases do not construct the differential, establish the modified
source candidate globally, settle the printed-source convention issue,
or prove irreducibility or an off-shell supergravity formulation.
