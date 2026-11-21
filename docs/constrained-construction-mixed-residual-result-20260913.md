# First all-charge auxiliary mixed residuals

September 13, 2026. Exact bounded diagnostic, not an auxiliary completion.

The frozen793-dimensional bosonic seed now has an explicit validated
factored circuit. Its imported shared Euler coefficients cancel the old
fermionic closure defect in all104857600 ordered-charge entries.

The remaining tensors are nonzero:

| Tensor | Exact entries checked | Nonzero numerator entries |
| --- | ---: | ---: |
|216 R_XB |142105600 |1315200 |
|R_BX |142105600 |1282240 |
|36 R_XX |643941376 |10257088 |

All1024 ordered charge pairs are included. The scale conventions and
exact factor definitions are frozen in the companion gate document.
The exported payload has complete per-charge/per-seed-block counts,
maximum numerators and coordinate checksums. It does not contain the
large dense residual arrays. Those are specified by the exact circuit.

The largest seed entries are L=1 and M36=225; old b=2 and f6=3.
Every arithmetic bound passed. All40960 independent int64 sampled dots
agree with the pedantic FP32 products. This independent check is sampled;
the primary residual enumeration and integrality checks are exhaustive.
All40960 changed-result controls are detected.

Normal, memcheck, synccheck and replay pass with identical reports and
payloads. Times were0.420s,2.392s,1.984s,0.367s. No solver or channel
inventory was rerun. Scientific coefficient operations ran on the GPU;
compilation, parsing, serialization and hashing ran on the host.

Seal on both machines:
`results/constrained_construction_mixed_residual_v1/sealed_report.json`
SHA256`cf4bf5f9372d5edeea638f3e69a1e6b192e38281eac0398695f9b860eb962cef`.
All24 bound input/artifact hashes were independently checked after retrieval.

The result supplies the actual next extension equations. A populated
seed block is not an invariant image or a rank certificate. The next
bounded step is to project these tensors onto little-group multiplicity
spaces using invariant input metrics. Scalar-U source embeddings and
algebraic elimination of auxiliaries remain separate requirements.
