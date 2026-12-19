# Imported first-slice GPU closure diagnostic

Date: 2026-10-29. This is a bounded execution of the proposed `(alpha,beta,p)=(0,0,0)` slice, not acceptance of P00/P01, the full P02 grid, an off-shell construction, or an irreducibility result.

## Execution and provenance

- Four historical component payloads were rehashed against `P00/legacy-layouts.json` before packing. The seven selected blocks occupy 1,313,140 bytes. `pack.json` records every source offset, block digest, and packed-file digest.
- The packed file was copied to an isolated stonkbot directory, `~/adinkra-p02-first-slice-20261029`, and its remote SHA-256 was checked: `dcc295a4d12a9cd046a486e20388c8cfb57e553d6bc1c24f7954042489fe7558`.
- The new source is `cuda/p02_first_slice_closure.cu`, SHA-256 `8f5c6f9be8cabc1de7b9ecd2b72b3de57b5aaf845152e2d7a5051f722744dec6`. It was compiled with CUDA 12.6, `-O3 -std=c++17 -arch=sm_89 -lineinfo`. The executable SHA-256 was `8ebb7854cc216cbacf9be416c382a48dd21166055f744926c4e1dde00956f6d8`.
- Immediately before launch, no GPU compute process was listed and the research queue lock was not held. Each run acquired that lock with nonblocking `flock`. No historical output was overwritten.
- The GPU constructed sparse row adjacency for BF, six_FB, and J9, then assigned one thread to every output cell. Reductions counted all cells and nonzero residuals; no dense closure tensor was allocated. Host work was restricted to input I/O, orchestration, and small receipt controls.

## Exact results

The CUDA kernel checked all 53,361 boson cells and 123,904 fermion cells, **177,265 total**, in each of five modes. The baseline had **zero nonzero residuals**. The four deliberately broken modes gave:

| Mode | Nonzero residual cells | Pinned cell residual |
| --- | ---: | ---: |
| Omit boson gauge term | 130 | `h_00 -> h_00`: -144 |
| Omit fermion Euler term | 2,029 | `psi_(1,1) -> psi_(1,1)`: -108 |
| Increase `BF[0,0,0]` by 1 | 1 | metric `(0,1)`: +72 |
| Increase `six_FB[0,0,0,1]` by 1 | 3 | metric `(0,1)`: -48 |

The normal-run JSON is `normal.json`, SHA-256 `d468677ab0830cd0f74d72026da0581a51fa23373375fc13dc95b5fd0d495795`. An ordinary repeat, memcheck, racecheck, and synccheck produced byte-identical JSON lines. The three sanitizer reports each had zero errors; racecheck displayed zero hazards. Independent local receipt generators reproduced the four pinned cell values directly from the historical payloads. The timed ordinary run took 0.19 seconds wall time, including CUDA initialization and all five modes, with 98,504 KiB peak host RSS. This is too small a slice to characterize GPU saturation.

## Interpretation and next gate

This verifies that the selected imported component coefficients satisfy their **historical gauge/Euler homotopy identities** over every cell of one charge-pair and momentum slice. Since the historical lifts were themselves derived from closure data, the result is an import, indexing, normalization, coverage, and mutation-control check, not an independent existence theorem. P00/P01 acceptance and the wider P02 specification remain open. The next meaningful step is an independently specified candidate parent/prepotential complex and a complete typed relation check, not extrapolation from this one slice.
