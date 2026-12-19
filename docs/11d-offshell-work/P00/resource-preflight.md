# Read and replay preflight

Date: 2026-10-28. This is a resource estimate plus read-only workload preflight. Remote occupancy and lock checks below are snapshots, not execution authorization or a launch guarantee. No new GPU job was launched.

## Bound inputs

The six pinned payload files total 358,114,992 bytes by their manifest lengths. A launch receipt must recheck their hashes; this note does not substitute that check. The arrays relevant to a direct coefficient replay are:

| Array | Entries | Bytes |
| --- | ---: | ---: |
| BF | 2,601,984 | 10,407,936 |
| six_FB | 28,621,824 | 114,487,296 |
| KB | 3,552,384 | 7,104,768 |
| KF | 1,362,944 | 2,725,888 |

Those four arrays contain 36,139,136 coefficients and occupy 134,725,888 bytes. The complete bosonic closure report records 309,920,688 coefficient checks; the complete fermionic report records 719,634,432 closure checks plus 2,725,888 inverse checks. Their prior prototype receipts are not an independent portable replay.

## Proposed GPU execution, not yet authorized

For the **selected first slice only**, direct resident inputs can be limited to one BF charge block (325,248 bytes), one `six_FB` momentum/charge block (325,248), one KF momentum block (247,808), one J9 charge-pair block (247,808), one H9 charge-pair block (45,056), one boson-lift charge-pair block (121,968), and the selected translation coefficient (4). Their exact sum is **1,313,140 bytes, or about 1.25 MiB**. A bit mask for all 177,265 outputs is 22,159 bytes when packed, or 177,265 bytes as a one-byte-per-cell reference; the 4,361 potential support keys need 17,444 bytes as 32-bit flattened indices. This input budget is far smaller than even the tight 11:22 VRAM snapshot, but it excludes the CUDA context, allocator reservations, adjacency construction, sanitizer overhead, service growth and any temporary output. It is a static budget, not a measured safe allocation or launch permission.

1. Recheck every input SHA-256 and ABI offset before transfer. Check the remote queue lock and all currently running jobs before any allocation or launch.
2. Benchmark the independent source-formula reconstruction as sparse index kernels, not a dense map product. Keep coefficient pages and exact residual reductions on device. The host only handles I/O, orchestration and small controls.
3. Tile by charge, vector and representation block. Avoid allocating a closure tensor: stream exact residual counts, maxima and first witnesses. An all-zero residual counter is meaningful only with an exact expected work-count match.
4. Use integer arithmetic or a proven per-tile exactness bound. Do not reuse the old FP32 accumulation bound without recalculating it for the independent kernel. Validate sign, phase, index and omitted-Euler mutations.
5. Run ordinary, sanitizer and independent small-control modes with immutable input/output hashes. Preserve old artifacts and use a new run directory.

No runtime estimate is justified until a benchmark and the remote progress/lock checks are recorded. GPU saturation is an empirical measurement, not an assumption from the matrix size.

## Read-only remote check at 2026-10-28 09:09 UTC

Stonkbot responded over SSH. Its RTX 4090 reported 23,372 of 24,564 MiB in use, 19% instantaneous compute utilization and 167.21 W. Two Ollama model-server processes used 14,272 and 590 MiB; two other services used 3,182 and 5,226 MiB. The research staging tree is `~/adinkra-codespace` (not a Git checkout); its shared queue-lock file exists and was not listed as held by `lslocks`. No active component/off-shell research process was found. No research job was launched, no process was stopped and no lock was acquired. Available VRAM was insufficient for a safe benchmark without negotiating the existing workload.

The remote tree has not been compared or synced against the current local working tree. No remote source or result should be treated as current solely because its directory exists.

At 09:16 UTC a second read-only check showed 23,374 MiB still allocated to the same four GPU processes and no listed holder of the research queue lock. Instantaneous compute utilization was 0%, but allocated VRAM remained unavailable. No workload was interrupted.

The remote host has CUDA 12.6 (`nvcc` V12.6.20), about 41 GiB available system RAM and 71 GiB free on its nearly full 1.8 TiB root filesystem. The two initially queried critical payloads were absent from the old `~/adinkra-codespace` staging tree. A second read-only search found all six frozen payloads in `~/adinkra-codespace-fixed18-canary/results/`; their remote SHA-256 values matched all six P00 manifest hashes. No data was transferred. The canary's source tree and lock state have not been validated as a current execution environment. VRAM was a blocker at the initial high-occupancy snapshot; later snapshots below show more space, without reserving it.

A read-only 11:31 UTC tool check confirmed `/usr/local/cuda/bin/nvcc` V12.6.20 and `/usr/local/cuda/bin/compute-sanitizer` 2024.3.0.0 are installed. This establishes tool availability, not a successful compile, sanitizer run or memory budget for the proposed kernel.

The canary itself is also a non-Git staging tree. Its queue-lock file exists and was not listed as held by `lslocks`; the checked component producer and runner hashes match the local files. The new P00/P01 work has not been synced there. A new replay must use an isolated output directory, not any historical producer path.

At 09:28 UTC a further read-only `nvidia-smi` check reported 18,229 of 24,564 MiB allocated, zero instantaneous compute utilization and 27.76 W. Existing Python processes held 3,182 and 5,226 MiB, and Ollama held 9,724 MiB. The root filesystem still had 71 GiB free at 96% used. This is more unallocated VRAM than the earlier snapshots, but it is not a reserved window or a measured safe memory budget for the proposed replay. No service was displaced and no job was launched.

At 09:58 UTC a read-only Tailscale SSH check reported 8,500 of 24,564 MiB allocated, zero instantaneous GPU utilization and 39 C. Two existing Python processes held 3,182 and 5,226 MiB; the earlier Ollama allocation was absent. The root filesystem still had 71 GiB free at 96% used. No component/off-shell research process was found beyond the SSH check itself. This snapshot is not a reservation, authorization, queue-lock check or GPU memory benchmark. No process was stopped, no data was transferred and no research job was launched.

At 10:24 UTC another read-only Tailscale check reported the same 8,500 of 24,564 MiB allocated, zero instantaneous GPU utilization, about 29 W, and the same two 3,182 and 5,226 MiB Python allocations. The root filesystem still had 71 GiB free at 96% used. No component/off-shell research process was found beyond the SSH command itself. No queue lock was acquired, no service was displaced, no data was transferred and no job was launched.

At 10:33 UTC a read-only Tailscale check again reported 8,500 of 24,564 MiB allocated, zero instantaneous GPU utilization, about 28 W, and the same two 3,182 and 5,226 MiB allocations. The root filesystem remained at 71 GiB free and 96% used. This is occupancy monitoring only, not a reservation or job authorization.

At that snapshot the arithmetic free VRAM was 16,064 MiB. The six pinned payloads total 341.53 MiB; even two uncompressed resident copies would total 683.05 MiB. Thus **input residency alone is not the current memory obstacle**. This does not reserve VRAM or bound a future kernel's scratch, allocator behavior, concurrent service growth or sanitizer overhead. A dense allocation for every bosonic and fermionic closure output coefficient would consume about 3,927 MiB at four bytes per cell and is explicitly unnecessary in the sparse plan. The remaining gates are reviewed execution scope, source/code synchronization, lock and job-progress checks, a complete support/coverage design, and measured kernel resource use.

At 10:38 UTC the GPU still reported 8,500 of 24,564 MiB allocated, zero instantaneous compute and the same two 3,182 and 5,226 MiB process allocations. A process-list check found no component/off-shell research process. No job was launched or stopped.

At 10:44 UTC the same read-only status held: 8,500 of 24,564 MiB allocated, zero instantaneous compute, the same two processes, no component/off-shell research process, and 71 GiB free disk at 96% used. No job was launched or stopped.

At 10:52 UTC a read-only Tailscale check again reported 8,500 of 24,564 MiB allocated, zero instantaneous compute, about 27 W, the same 3,182 and 5,226 MiB service allocations, and 71 GiB free disk at 96% used. The only process-list matches for the research-pattern query were the inspection command itself. No queue lock was acquired, no service was displaced and no research job was launched.

At 10:59 UTC allocation rose to 9,263 of 24,564 MiB because an existing model server held 758 MiB alongside the same 3,182 and 5,226 MiB services. Instantaneous compute was zero and disk remained 71 GiB free at 96% used. A read-only process and lock check found no off-shell research process or held research lock. No service was displaced and no research job was launched.

At 11:04 UTC the model server's allocation had disappeared and GPU allocation returned to 8,500 MiB. At 11:13 and 11:17 UTC another model server used about 798 MiB, lifting the total to 9,303 MiB. At 11:22 UTC that existing model server grew to 14,272 MiB, lifting total allocation to 22,777 of 24,564 MiB while instantaneous compute remained zero. The root filesystem was still 96% used with 71 GiB free. No off-shell research process or held research lock was visible. The remaining arithmetic VRAM at that last snapshot was only 1,787 MiB, not a reserved or measured safe window. No existing process was stopped and no research job was launched. At 11:26 UTC the model server had released its allocation again, leaving the two standing services at 8,500 MiB.

From 11:31 through 12:23 UTC, read-only checks found only the same two standing services at 8,500 MiB GPU allocation, zero instantaneous compute and no off-shell research process or held research lock. A brief 758 MiB model-server allocation appeared at 11:39 UTC and cleared by 11:43 UTC. This is monitoring only; no new research calculation was started.

At 12:41 UTC one existing model server raised total allocation to 18,229 MiB, then cleared by 12:56 UTC. At 13:10 UTC two model-server processes held 14,232 and 592 MiB alongside the standing services, raising total allocation to 23,334 of 24,564 MiB, with zero instantaneous utilization. No off-shell process or held research lock was visible. These swings do not provide a reservable safe benchmark window; no process was stopped and no research job was launched.

Read-only checks at 13:24, 13:38, 13:53 and 14:07 UTC continued to find the same two standing services plus changing model-server allocations. Total GPU allocation ranged from 19,004 to 23,332 MiB, with zero instantaneous utilization at each check. No off-shell process or held research lock was visible, and all 28 deterministic local receipts remained byte-identical. No remote research job or transfer was initiated.

At 14:21 and 14:35 UTC the existing model workload was actively using 23 to 27% of the GPU with 22,737 to 23,328 MiB allocated. At 14:50 UTC utilization was momentarily zero but allocation remained 22,777 MiB; at 15:04 UTC it was 23% with 22,779 MiB allocated. No off-shell process or held research lock was visible. No service was stopped and no research job was launched.

From 15:18 through 16:01 UTC, read-only checks saw existing model-server and service allocations between 18,229 and 23,326 MiB and utilization from 2% to 61%. No off-shell process or held research lock was visible. All 28 local receipts remained byte-identical. No new GPU calculation or transfer was initiated.

At 16:57 UTC the GPU reported 94% utilization and 17,923 of 24,564 MiB allocated. The previous uvicorn PID 3362 was absent; a replacement uvicorn PID 968444 held 2,870 MiB alongside the standing UI process and a 9,730 MiB model server. A follow-up process check confirmed the replacement uvicorn process was active. Disk had fallen to 70 GiB free and 97% used. No off-shell process or held research lock was visible. The service change was external; no service was stopped or restarted by this work.
