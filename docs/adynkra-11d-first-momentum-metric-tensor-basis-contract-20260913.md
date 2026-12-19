# Constructive first-momentum metric comparison bases

## Spaces and success criteria

Input W'=V tensor Sym^2(V), with lower coordinate indices (p,h1,h2).
The gauge polynomial has lambda degree two and exterior theta degree six.
Its ambient equivariant dimension is 22, with ideal dimension three.
The target has lambda degree three and theta degree five; ambient dimension
49, ideal dimension 17. These upper bounds come from the separately bound
inventory, not from a numerical stabilization assumption.

Success requires: covariant graph tensors, a nonzero 22-by-22 or 49-by-49
coefficient minor modulo 65521, both inverse products equal identity,
zero remaining sampled tail, and the expected ideal-first pivot count.
A minor alone proves a lower bound. Combined with the exact character upper
bound, it proves completeness of the corresponding ambient tensor basis.
It does not construct a differential or solve the source comparison.

## Graph definition

Gauge seed: (lambda C Gamma[r0] lambda)(theta C Gamma[r1] theta)
(theta C Gamma[r2] theta)(theta C Gamma[r3] theta).
Ranks r0 in {1,2,5}; r1,r2 in {0,3,4}, with r1<=r2;
r3 in {0,3,4,7,8,11}. The last vertex permits dual form ranks.

Target seed: (lambda C Gamma[r0] lambda)(lambda C Gamma[r1] theta)
(theta C Gamma[r2] theta)(theta C Gamma[r3] theta).
Here r1 ranges 0..5, r2 in {0,3,4}, and r3 in the same six-rank set.
No claim of exhaustive graph-generation is needed beyond covariance and
reaching the independent upper bound. Failure to reach it is not a theorem.

Each of the three external vector slots either attaches to one of the four
bilinear vertices, or two external slots contract with each other while
the remaining one attaches to a vertex. All 64+12 possibilities are included.
The internal vertex degrees determine six nonnegative edge multiplicities.
At every bilinear vertex, slots are ordered by neighboring vertex number.
Each internal parallel-edge group contributes its factorial. Metric signs
come from every contracted timelike pair and from lowering the three
external coordinate indices. Both symmetric placements of h are summed,
except on its diagonal, which has one coordinate placement.

For each coefficient, Clifford masks at the first three vertices determine
the fourth by XOR with the three external axis masks. Occupied vector labels
have two, four, or six vertices. All 1, 3, or 15 perfect matchings respectively
are enumerated. Antisymmetry signs are the sorting signs at each vertex.
The last theta pair is increasing. All increasing theta partitions are
included: 90 labeled pair partitions for the gauge, and 30 partitions with
one lambda-theta slot for the target. Each theta pair supplies factor two;
the lambda pair supplies one on the diagonal and two off diagonal.
The target sums distinct choices of its single lambda, without multiplying
repeated lambda values. Reversing an antisymmetric lambda-theta matrix entry
introduces the explicit transpose sign.

## Sampling and validation

Samples respect the Clifford XOR support condition. They include generic,
trace and divergence metric/momentum coordinates, and several lambda-rank
and theta-pair biases. Biased theta sampling falls back to unrestricted
sampling after 16 unsuccessful attempts. This prevents certain fixed XOR
classes from repeatedly choosing an impossible distinct exterior subset.
The first gauge version stopped at its sample guard before evaluation;
it is retained as failed history, not a certificate.

All graph, coefficient, rank and inverse arithmetic is device work. The
host performs compilation, orchestration, hashing and input/output.
Memcheck, synccheck, normal and replay must all pass, with identical reports
and binary payloads. No irreducibility or off-shell claim follows.
