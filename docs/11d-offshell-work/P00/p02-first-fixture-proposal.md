# Proposed first P02 closure fixture

Date: 2026-10-28. **Proposal only.** P00 and P01 are not accepted, P02 is not started, and this note authorizes no remote run, deployment, data transfer or historical overwrite.

If the narrow internal-formal import gates are accepted, use one fixed charge pair and one momentum coefficient before attempting the full 528-by-11 grid:

```text
charge pair (alpha,beta) = (0,0), pair index 0
momentum coefficient p0, axis index 0
field rows and columns: all 231 bosons and all 352 fermions
ring: Q[p0,...,p10], with both stored six_FB and the derived FB=six_FB/6 named explicitly
```

The complete output for this slice has 53,361 bosonic and 123,904 fermionic cells, 177,265 total. The pinned BF and `six_FB` sparsity gives 5,976 bosonic and 8,340 fermionic nonzero input-product **contributions** for the two anticommutator paths, against 37,566,144 and 57,243,648 dense inner multiplies respectively. Contribution counts are not unique output cells. A sparse GPU kernel must either check every output cell or prove complete zero support from all imported product, translation, gauge and Euler terms. It must not infer full coverage from nonzero events alone.

The seven direct selected input blocks total 1,313,140 bytes before CUDA context, scratch or sanitizer overhead, as itemized in `resource-preflight.md`. This makes the first-slice input itself cheap to keep resident, but it does not guarantee a safe shared-GPU window or authorize a launch.

Import the relevant blocks from the pinned `QGAUGEP1`, `EQSUSYP1`, `BOSGAUH1` and `FERMEUH1` layouts with explicit basis labels, normalization envelopes, input hashes and exact integer arithmetic. Reconstruct the **stored scaled-integer** identities at this fixed slice, writing `S=six_FB`:

```text
R_B = BF_0 S_0,0 + BF_0 S_0,0 - 12 TR_0,0 I_B
12 R_B(metric rows) = (K_B H_B)(metric rows)
 9 R_B(three-form rows) = (K_B H_B)(three-form rows)
R_F = S_0,0 BF_0 + S_0,0 BF_0 - 12 TR_0,0 I_F
 9 R_F = J9_0 KF_0 + K_F H9_0
```

The duplicated products are intentional because `alpha=beta=0`. These equations retain the historical `six_FB` scaling; if a typed operator uses `FB=S/6`, its factors and translation/gauge/Euler terms must be converted together. The implementation must bind the padded boson stride and each map's source/target type before launching. Use the exact coefficient equations in the pinned producer sources and `P00/component-samples-v4.json` as the authority for indexing.

Two compact controls are already pinned in `minimal-closure-witnesses-v1.json`, independently read from the four hashed historical payloads:

| Cell | Product | Translation | Closure | Required witness | Omission residual |
| --- | ---: | ---: | ---: | ---: | ---: |
| Boson `h_00 -> h_00` | 0 | 12 | -12 | `12 closure = K_B H_B = -144` | -144 without gauge |
| Fermion `psi_(1,1) -> psi_(1,1)` | 0 | 12 | -12 | `9 closure = J9 KF = -108`, gauge contribution 0 | -108 without Euler |

The raw fermion `H9` lift at the latter cell is -108, but `K_F` kills it because the field's vector index is 1 while the selected momentum is `p0`. Thus this is a clean Euler-needed witness, not an accidental zero lift. These two cells should fail under deliberate omitted-gauge and omitted-Euler mutations, respectively. They are regression controls, **not** a full replay or a new obstruction theorem.

The product zeros in both rows are structural in the pinned input: the selected `six_FB` column for `h_00` is zero across all 352 fermions, and the selected BF column for `psi_(1,1)` is zero across all 231 bosons. The receipt generator checks both complete columns, so these witnesses do not rely on a cancellation between nonzero products.

For an input-data mutation rather than a missing-term mutation, `product-mutation-witness-v1.json` pins a third cell, metric row 0 and column 1. Its sole nonzero product contributor is `BF[0,0,0]=-2` times `six_FB[0,0,0,1]=3`. The baseline scaled residual is zero; separate isolated `+1` mutations to these entries would give scaled residuals `+72` and `-48`. This is an exact local prediction for the future kernel test, not an executed mutation or proof of full-slice coverage.

The first execution must use a new isolated output directory, an independently checked queue lock and job-progress state, no service eviction, and measured ordinary/sanitizer/mutation runs. CPU work is limited to I/O, orchestration and the tiny independent controls. Only after complete 177,265-cell exact coverage and mutation failures should a wider P02 run be reviewed.

`gpu-coverage-design.md` describes a full-grid first-slice GPU control that counts every cell without storing the dense output, followed only after validation by a separately benchmarked sparse-support path. This avoids treating a sparse contribution count as a coverage certificate.

The static imported-map support union in `first-slice-support-v1.json` narrows a later sparse path to 4,361 potential output cells, with row-major mask digests for exact comparison. The first execution should still visit all 177,265 cells, since the support generator has not been implemented or independently compared on GPU.
