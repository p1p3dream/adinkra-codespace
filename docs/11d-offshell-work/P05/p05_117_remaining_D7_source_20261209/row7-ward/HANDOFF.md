# Row 7 actual signed Ward source bank

Scope: the pinned 120-entry open-j request covector for ordinary frame
[1,3,252,65215]. The payload is in the old120 Ward covector convention
(prime 65521), after the weighted identity/linear/squares/cubics but before
center, native seed contraction, and final packet prefactor. It is not a
physical scalar or a rank statement.

The writer uses the unchanged Rust payload ledger library extracted from
the signed-shard package SHA def5a88cef2bf9f6869a42c5f559b51086581a880ef8428aec9ec428853bce1c.
Every ledger has 25 canonical node/destination-grade coordinates.
The full-source Plan request marker [lead, bank_size, 0, 0, 0] is not a
native coordinate: operator binding includes the ordered word, complete
bank digest, field weight, generator implementation SHA, literal root SHA
and exact upstream artifacts. Grade means destination Laurent coefficient
grade, not the source grade used for interpolation. Compact lead 9 identity
is separately sealed and audited key by key.

The two prior checked lead 3 sample payloads were reused without an operator
rerun; the assembled [3] linear also reproduces the prior independent
240-key hash. All other payloads were evaluated only in whole lead-bank
shards. The separate audit executable traverses every sealed chain with
the captured lead receipt pins, checks the requested signed weights and
binds each plan to an independently extracted source bank, then remerges
with a BTreeMap, checking every per-lead payload and the compact identity.
It does not rerun Ward arithmetic or claim independent algebraic
recomputation of every shard.

Lead 3 is linked from the earlier isolated complete-lead workspace and its
exact generator source is preserved as lead3-builder.rs. The compact lead 9
was sealed by lead9-builder.rs; the remaining leads use src/main.rs.
Copy the linked lead3 directory and upstream files rather than preserving
absolute symlinks when relocating. Each lead is a one-worker serial writer.
For a capped partial resume, pass a captured word index, shard count and
independently stored head, and externally pinned heads for completed
preceding words. Do not derive resume heads by trusting a mutated ledger.
The historical ledgers and resumed data must keep their original generator
identity; do not edit a builder file in place.
