# Complete coefficient-support screen of the frozen Euler defect

Date: 2026-10-30. This is a full-index **support and gauge-boundary screen** of the pinned `J9_(alpha,beta) KF_p` product, not a rank or Lorentz-module decomposition.

The GPU visited all `11 * 528 * 352 * 352 = 719,634,432` coefficient cells. At each basis momentum `p=e_j`, the fermion gauge image is the 32-row vector-spinor group `j`. The screen counted products mapping gauge-input columns to transverse output rows and counted nonzero coefficients in the 320-by-320 transverse quotient block for each charge pair and momentum. All **5,808 gauge-input-to-transverse boundary counts were zero**. Every charge-pair/momentum quotient block was nonzero. Their total nonzero coefficient count was **11,476,864**.

The input Euler and fermion-homotopy payloads matched their pinned SHA-256 values before launch. The source is `cuda/p04_all_pairs_all_momenta_defect.cu`, SHA-256 `4170428d8489d6a902c25150ad6f2634fee5e62581b08ebbb5c805fc8cc6801f`; result JSON SHA-256 `e5b28d2eac71e02c5d65b18c70ed267afb430c6b63228015bab89eed481e2538`. The first momentum's 528 per-pair records matched the earlier independently run `p0` screen byte for byte. Memcheck had zero errors and reproduced the result JSON. The ordinary command took 0.28 seconds wall time including input I/O and CUDA initialization; no claim of sustained GPU saturation follows from this small run.

Per-momentum quotient nonzero totals were `[1169920, 1169920, 1038880, 1038880, 1038880, 1038880, 1038880, 1038880, 1038880, 1038880, 825984]`. `p04-all-momenta.json` retains the charge-pair index and six integer summary fields for every one of the 5,808 blocks.

The zero boundary result means this particular Euler product induces a map on the **field-level gauge quotient at each nonzero basis momentum**. It does not establish polynomial gauge descent for all momenta, supercharge descent, exact ranks of all quotient blocks, independent Lorentz defect classes, or an off-shell auxiliary construction. The exact 145-rank certificate remains specific to pair `(0,0)` at `p=e0`.
