# pD16 tail resume, September 9, 2026

## Completion verified September 10

The tail finished September 9 at **23:30:41 MDT**. All **29/29** tail jobs and
**244/244** non-scalar projector jobs are complete. Their **426 rows**, plus the
four separately certified scalar rows, complete **430/430 pD16 branch rows**.

All 244 projector files were recovered locally, structurally validated against
the manifest, and SHA-256 matched against the remote copies. The scalar payload
hash was also checked against its saved receipt. This audit did not rerun the
mathematical GPU calculations.

Audit: `results/q2_stage/pa_globality_pd16_projectors_v1/completion_audit_20260910.json`.

Connection that worked: `ssh brandon@stonkbot`. GPU was idle when checked.
No follow-on workload was launched. This completes the requested pD16 projector
batch, not the full global differential or an unrestricted theorem.

The section below records the earlier in-progress milestone.

## Verified milestone at 10:32 MDT

The first `10102 -> 00101` projector, ordinal 233 (copy 1), passed with the
capacity-v5 executable. The active runner continued to ordinal 234.

- 234/244 non-scalar projector jobs completed.
- 416/426 non-scalar rows plus four scalar rows: 420/430 branch rows.
- 19/29 originally unfinished jobs completed; ten jobs still unfinished.
- Domain 33,492; rank 33,491 at all three primes; nullity one.
- Exact residual zero; mutation residual 33,795; one replay partition.
- New output copied locally and checked against the manifest/header gates.

This completes one projector, not the full global differential or a universal
nonexistence theorem.

## Workload and provenance

Remote root: `/home/brandon/adinkra-codespace-fixed18-canary`.
Runner: `scripts/resume_pa_pd16_tail.py`, using an explicit executable path and
SHA-256. Its exclusive lock prevents duplicate tail runners. The latest run is
identified by `results/q2_stage/pa_globality_pd16_projectors_v1/latest_tail_resume.txt`.

Production binary:
`results/q2_stage/pa_globality_pd16_capacity_v5/pa_globality_projector`

SHA-256:
`c63dcb1c7f143bc9ca32f607a4b6be49fd0ce0a7855c2c638e87f6164bf6b4d6`

Build definitions:

- `PA_PROJECTOR_MAX_DOMAIN=40000`
- `PA_ENDPOINT_SHARD_SIZE=2`
- `PA_STREAM_SKETCH_SLABS=1`
- `PA_PARK_REPLAY_TABLE=1`

The frozen original binary remains unchanged. Source snapshots, dependency
hashes, regression receipts, and comparison scripts are saved in the capacity
variant directories under `results/q2_stage/`.

## Failures and fixes

1. Original 32,768-column ceiling stopped domain construction. A separate
   40,000-column build resolved that guard, but was not sufficient for memory.
2. The resident 8.9 GiB sketch overlapped large temporary source allocations.
   Smaller shards alone still exhausted VRAM.
3. Exact sketch slabs now run on GPU and are staged unchanged to disk through
   a 64 MiB host buffer. The complete sketch is loaded onto GPU only after
   source construction. The source/shard ordering and full coefficient payload
   were regression checked.
4. Replay's 4 GiB hash table caused another allocation failure at the final
   source shard. An isolated probe reproduced it: a 1,231,702,420-byte request
   with only 391,970,816 bytes free.
5. Parking the replay table in pinned host memory during source construction
   allowed that same final shard to complete in the isolated probe. The table
   is restored unchanged before GPU accumulation. Its capacity and exact
   residual checks are not reduced.

All scientific coefficient arithmetic, basis/rank computation, reconstruction,
and replay accumulation remain on GPU. CPU handles metadata/control and raw
transfers/file I/O. This is not literally a zero-CPU implementation.

## Measured cost for ordinal 233

Successful run: 08:59:16 to 10:28:34 MDT, approximately 89m18s.

- Domain/sketch phase, including staging: 2,704.74 seconds, about 45m05s.
- Solve: 1,225.82 seconds, about 20m26s.
- Remaining replay and overhead: approximately 23m47s.
- Replay table parking/restoration: 33.576 seconds, included above, about
  0.63% of total elapsed time. This is not a measurement of all CPU overhead.

GPU utilization is not an optimality proof. Source construction is repeated
across stages, shards, and copies. No claim is made that the 89-minute runtime
is unavoidable.

## Validation

- Capacity-only build: four comparisons to fresh frozen-v2 runs, including a
  2,756-column/four-dimensional-kernel case.
- Two-endpoint sharding: three GPU kernel comparisons after descriptor
  alignment, including a 1,970-column case and deliberate corruption checks.
- Disk-staged sketch: byte-identical mathematical headers/payloads against
  resident-sketch fixtures for ordinals 1, 2, 36.
- Parked replay table: the same three full-payload regressions passed,
  including nullity two; targeted final-shard memory probe passed.
- Capacity-v5 full production ordinal 233 then passed its three-prime rank,
  reconstruction, complete exact replay, and mutation gates.

Timing/memory telemetry is excluded from byte comparisons. Historical v1
fixtures can use different descriptors; corresponding fresh frozen-v2 runs
were used where necessary to isolate the implementation change.
