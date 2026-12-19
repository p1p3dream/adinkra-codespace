# Second bounded P02 import: charge pair (0,0), momentum 1

Date: 2026-10-31. This is a second **internal formal-coefficient diagnostic**. It does not accept P00/P01/P02, establish a physical source normalization, construct an auxiliary multiplet, or prove irreducibility.

## Scope and preflight

The tranche changes the first completed slice's momentum from `p=e0` to `p=e1` while retaining `(alpha,beta)=(0,0)`. It exercises a different `six_FB` block, `KF` block, translation coefficient, metric/form gauge-incidence pattern and fermion gauge-row group. The packed seven blocks again total 1,313,140 bytes. `scripts/offshell11/p02_p1_pack.py` rehashed all four full historical source files against `P00/legacy-layouts.json` before extracting the new blocks; the packed SHA-256 is `1d040ca534167386bdc2cb910e96908f1cacb2577c69805f208ec6e69a26a73f`. Its block offsets and hashes are in `results/offshell11_p02_p1_20261031/p1.bin.json`.

The selected BF, six_FB, J9 rows have maximum degrees 3, 8, 11 and coefficient magnitudes 2, 3, 96. Selected KF, H9 and boson-lift maxima are 1, 108 and 108; translation is 1. These give conservative per-cell absolute residual bounds 792 for metric rows, 540 for form rows and 2,136 for fermion rows. They are safely within signed 32-bit arithmetic, including the four tested mutations. This is a bound for this slice, not a full-grid overflow certificate.

Immediately before execution, stonkbot reported 78 MiB GPU memory in use, 23,996 MiB free and no compute process. The shared research queue lock at `~/adinkra-codespace/results/scalar_source_certificate_queue/queue.lock` was acquired nonblocking for the ordinary and sanitizer runs. No other workload was interrupted or displaced. CUDA 12.6 compiled `cuda/p02_p1_closure.cu` with `-O3 -std=c++17 -arch=sm_89 -lineinfo`; source SHA-256 `3ca38df786c8a6a2ef4a95bbb95051819bb074512cac63cbc54a81f824f96ae3`, remote binary SHA-256 `fe589a82965f151892f6dd98f25d6578cde7402fb6fd42f1c99d75e866b056ab`. The remote run was isolated in `~/adinkra-p02-p1-20261031`.

## Exact result

The CUDA code builds bounded sparse adjacency on device, builds the p=1 gauge-incidence map on device, and visits every one of the 53,361 boson and 123,904 fermion output cells. Each cell reduces its integer residual without allocating a dense output tensor. Device block reductions aggregate coverage and error counters. Host operations are input I/O, orchestration and the small independent selected-cell control.

| Mode | Nonzero residual cells | Independent pinned cell |
| --- | ---: | ---: |
| Baseline | 0 | all three pinned cells zero |
| Omit boson gauge | 130 | metric row 1, column 0: `-72` |
| Omit fermion Euler | 2,029 | fermion row 33, column 1: `+108` |
| Increase `BF[0,0]` by 1 | 1 | metric row 0, column 0: `-72` |
| Increase `six_FB[p=1,charge=0,0,0]` by 1 | 3 | metric row 0, column 0: `-48` |

Every mode counted exactly 177,265 cells. Ordinary, memcheck, racecheck and synccheck emitted the same JSON line; memcheck and synccheck each reported zero errors, and racecheck reported zero hazards. `scripts/offshell11/p02_p1_controls.py` independently reconstructs the three pinned baseline cells and five displayed mutation values from the packed bytes. The ordinary JSON SHA-256 is `981b2446b3e2c2cbe717a0d8145e6cef34e83886df933f896b087421c4e42110`; the selected-cell control SHA-256 is `05b69f5629094c21d3ce40bb2a469f5add10820f7599a9d8eba8a0c892141d3a`. Ordinary wall time was 0.22 seconds including CUDA initialization, with 98,524 KiB host RSS. This short slice does not measure sustained GPU saturation.

This verifies another 177,265-cell internal historical gauge/Euler identity slice, now at a different momentum. It is **not** an independent derivation of those historical lifts from the published physical theory. Two of the 5,808 charge-pair/momentum slices have now been checked by these bounded P02 imports. The next nonredundant tranche should use `alpha != beta`, because it must compute both charge orderings rather than doubling one product. A full P02 acceptance would also need complete grid coverage, independent source normalization and the P00/P01 gates; this note claims none of them.

Reproduce the local pack and controls with:

```sh
python3 scripts/offshell11/p02_p1_pack.py <new-output>.bin
python3 scripts/offshell11/p02_p1_controls.py <new-output>.bin
```
