# Mixed-charge P02 import diagnostic at `(alpha,beta,p)=(0,1,0)`

Date: 2026-10-31. This is the first bounded P02 slice with distinct charge indices. It checks an internal historical coefficient identity, not P00/P01/P02 acceptance, a physically normalized source law, an auxiliary completion, or irreducibility.

## Input and execution boundary

The nine packed blocks contain `BF_0`, `BF_1`, `six_FB_(p0,0)`, `six_FB_(p0,1)`, `KF_p0`, `J9_(0,1)`, `H9_(0,1)`, the boson lift for pair `(0,1)`, and its translation coefficient. The two charge orderings are evaluated separately, then added. The bosonic product is `BF_0 six_FB_1 + BF_1 six_FB_0`; the fermionic product is `six_FB_0 BF_1 + six_FB_1 BF_0`. This is not the doubled diagonal-charge shortcut used for `(0,0)`.

`scripts/offshell11/p02_mixed01_pack.py` checked the complete SHA-256 and length of all four historical source payloads against `P00/legacy-layouts.json` before extracting 1,963,636 bytes. Its source byte offsets and block hashes are in `results/offshell11_p02_mixed01_20261031/mixed.bin.json`. Packed SHA-256: `6ba15ad690b7dd30f2b49e7f8aaf987769f4059a2fa3d1a4b4c3aa90369e6cdf`. The selected translation coefficient is zero and the entire selected boson-lift block is zero, so omitting boson gauge would be a vacuous control here; no such claim is made.

The two BF blocks have maximum row degree 3 and coefficient magnitude 2; the two six_FB blocks have degree 8 and magnitude 3. The selected J9 has degree 11 and magnitude 36, KF magnitude 1, H9 magnitude 27. Conservative absolute residual bounds are 432 for metric rows, 324 for three-form rows and 1,287 for fermion rows, including the tested one-unit input mutations. Signed 32-bit arithmetic is safe in this tranche. These bounds do not transfer to the remaining grid.

Stonkbot was checked immediately before launch: 78 MiB GPU memory in use, 23,996 MiB free, no GPU compute process. The shared research queue lock at `~/adinkra-codespace/results/scalar_source_certificate_queue/queue.lock` was acquired nonblocking for all runs. No service or research job was stopped. CUDA 12.6 compiled `cuda/p02_mixed01_closure.cu` with `-O3 -std=c++17 -arch=sm_89 -lineinfo`; source SHA-256 `2b25b92d58b8494743b781508024d9daefb642d397e2ca08ada7c90477f2f7c7`, binary SHA-256 `24b080ce72634a08cb0d86c6504e20837ccaa051d5a5a8f13c1605073a60873b`. Execution used the isolated directory `~/adinkra-p02-mixed01-20261031`.

## Exact result and controls

The GPU constructed four sparse product adjacencies and the J9 adjacency, then evaluated every 53,361 boson and 123,904 fermion output cell with exact integer arithmetic. No dense closure output was allocated. Each of the seven modes covered exactly 177,265 cells.

| Mode | Nonzero residual cells | Pinned residual |
| --- | ---: | ---: |
| Baseline | 0 | zero |
| Omit fermion Euler | 870 | fermion `(0,33)`: `-54` |
| Omit fermion gauge | 40 | fermion `(0,1)`: `+27` |
| Increase `BF_0[0,0]` by 1 | 4 | boson `(0,153)`: `+24` |
| Increase `BF_1[0,1]` by 1 | 4 | boson `(0,153)`: `-24` |
| Increase `six_FB_1[0,153]` by 1 | 6 | boson `(0,153)`: `-24` |
| Increase `six_FB_0[1,153]` by 1 | 6 | boson `(0,153)`: `-24` |

The independent source-index control reconstructs the key boson cell as two nonzero orderings, `-4+4=0`. It pins the four mutated source entries at original byte offsets `32`, `325284`, `10733828`, and `10409504`, then recomputes all six listed residuals directly from packed arrays. Script: `scripts/offshell11/p02_mixed01_controls.py`; control receipt SHA-256 `816618dd8e16d4bd90ad27460a9ffad05c74dc63736db3a5bb8df8ade5152a7d`.

Ordinary and repeat runs were byte-identical. Memcheck and synccheck reported zero errors, and racecheck reported zero hazards; each sanitizer reproduced the ordinary JSON line. Ordinary wall time was 0.21 seconds including CUDA startup, with 99,420 KiB host RSS. The normal JSON SHA-256 is `76518102a87591d1ee5dfe2b1fa9a24eb1784b13c690a78e86c6db001a0afc30`. This small run is not a sustained utilization benchmark.

This gives three bounded, separately checked P02 slices out of 5,808. It does not establish all-index coverage, correctness of the historical lifts as physical transformations, or closure for a new parent/prepotential. The remaining grid requires its own typed coverage, bounds, controls and source bridge; no inference from this slice is made.
