# Reference-core resource limits

Date: 2026-10-28. These are code-enforced limits or asymptotic bounds, not a production benchmark.

| Path | Memory bound or guard | Consequence |
| --- | --- | --- |
| Strict JSON fixture parser | Input at most 1,000,000 bytes | Not suitable for full legacy arrays. |
| `OFF11MP1` stream verifier | One coefficient record at most 4,096 bytes, fixed header, one previous term key and SHA state | Sequential verification has O(1) working memory in the term count. The reader does not construct a map. |
| `OFF11MP1` bounded reference reader | Caller cap at most 10,000 terms, checked against declared stream count before map construction; each coefficient record at most 4,096 bytes | Builds a bounded `TypedMap` while reading but returns it only after full footer validation. Memory is O(accepted terms), so this is not a production large-map reader. |
| `OFF11MP1` in-memory-map writer | Source `TypedMap` already resident in memory | Deterministic fixture output only. |
| `OFF11MP1` sorted-iterator writer | One fallible input term, previous key, at most 4,096 coefficient-text bytes, fixed header and SHA state | O(1) working memory in emitted term count, assuming the caller's iterator is bounded. A declared exact term count is required before writing, so an external count pass may be needed. Failure can leave partial output. |
| `OFF11MP1` shard merge | 1 to 1,024 seekable shards; one parsed term, cursor, header and heap key per shard, coefficient text at most 4,096 bytes | O(shards times maximum parsed coefficient size) working state plus exact-arithmetic temporaries. Two full streaming passes after input verification; no measured production RSS or throughput yet. |
| Homogeneous separator | At most 10,000 multiplier monomials per generator | Complete only for a declared sector within the cap. |
| Null-quadratic division | At most 100,000 rewrite steps and 100,000 active terms | Failure returns `ResourceLimit`, not a false zero remainder. |
| Constant rank determinant | Rank at most 6 | Small exact fixture certificates only. |

`BTreeMap` per-term heap overhead, large-map composition peak memory and shard merge cost have not been measured. The BF and `six_FB/6` fixture importer now counts and streams selected metric and three-form slices without constructing a `TypedMap`, with full payload hashes before and after each output. The first two slices remain byte-identical to their earlier fixtures, and the new two pass independent full-byte reconstruction. This is not a full-array throughput benchmark. No production 11D map should be loaded into the reference core before those bounds and the GPU execution plan are reviewed. The 306-byte cross-language fixture is not a size benchmark.
