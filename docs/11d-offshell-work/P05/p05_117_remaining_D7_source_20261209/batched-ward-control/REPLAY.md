# Whole sparse-row ordered Ward transform

Release Rust source-only microbenchmark. Inputs are synthetic except the two
archived coefficient covectors (no archived physical seed, no site terminal).
No row7 input, production, or GPU. Run offline from this directory with
`cargo run --release --offline`. Input symlinks point to immutable archived
algebra data, checked against the four digest literals in source.

## Exact algorithm

Partition the covector into source grades r0. For each signed **ordered** word,
each external interpolation node s=1..5 and destination grade r, apply the
spin subsequence for each choice of word-position mask G. Memoize its *ordered*
prefix on the whole r0 bank, shared across words. Combine the spin banks into
destination grade r with coefficients f_word * L_{r0}(s) * s^r BEFORE
evaluating the orbital jet; r0 must not be replaced by r in the coefficient.
The remaining positions H retain their labels and order in the symbolic
word jet c_X(s), generated from the full original word. A choice X of a
nonempty subset of H contributes theta(c_X) followed by the remaining
complement; iterate all ordered partitions of H, weighted by 1/l! for l
blocks. Each intermediate theta and each subproblem merges identical scalar
coordinates linearly over F_65521. The empty word is identity by Lagrange
interpolation. Sum signed outputs after the ordered derivative, not by
commuting n and Casimir terms in intermediate coordinates.

Proof by induction on block count: for each partition's first block X,
linear theta distributes over all coefficients in the intermediate bank,
and the inductive ordered tail on H\X distributes over its result. Thus
each contribution equals the corresponding term in the per-atom literal
expansion, and every ordered partition is counted exactly once. Regrouping
source grades after applying their distinct interpolation coefficients is
valid because theta depends on destination grade and interpolation node only.
The spin memo likewise caches the exact ordered prefix, not its sorted
multiset. Covers both mixed second and mixed third derivatives, including
all ordered partitions and mixed spin/jet splits, without intermediate
weight gating.

Production integration must preserve lead tags. First form signed compact
bank Z_9 and separate banks Z_b for b=0..8 with the n-form embedding and
orientation already applied. Dispatch exactly one batch per present lead:
Z_9 takes Id and nine squares, each Z_b takes [b] and nine [b,a,a]. Never mix
distinct leads into a single input bank before applying their distinct
operators. At most 81 distinct cubic batches irrespective of atom count,
rather than one cubic per atom and square generator. Distinct outer
nodes are likewise not combined ahead of their separate c_X(s).

Synthetic meter ceiling is 100 million moves per word, deliberately not
a production cap. Synthetic batch counts include extra map-add operations
from accumulating whole intermediate banks; literal counts include terminal
merge. Timings are one release run and omit static table parsing and tangent
basis initialization equally. Neither batch memory nor per-shard production
cap is qualified here. The next safe integration step is capped resumable
lead/ordered-word/node/grade sharding into signed output merges, checking
live support and charging all moves at range boundaries. The hash-based
spin cache in this microbenchmark is not production-memory-bounded.
