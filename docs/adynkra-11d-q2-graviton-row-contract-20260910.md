# First q2 coupled block: derivative-Riemann row contract

## Status: degree correction supersedes the initial coupling proposal

The inventory uses q as momentum order, not as the index of a consecutive
chain arrow. Its local PBW symbol is `p^q D^(w-2q) Psi`, with weights
`PH=16, Ph=17, PA=17, Ppsi=18`.

The previously proposed `F(D P2 - Q P1)` and associated 404-column assembly
are not grade-matched. Do not launch a rank computation using that contract.
The corrected physical h/psi q2 row is

\[
F_h\big(D_+ P_h^{(2)} + D_- P_h^{(1)}
           - Q_{h\psi}P_\psi^{(2)}\big).
\]

Here D+ raises exterior degree, whereas D- contracts one exterior derivative
and contributes one momentum factor. Before Fh, all three terms have bidegree
`p^2 D^14`; after Fh, `p^4 D^14`. Their coefficient widths are 24, 14 and 109,
respectively, giving a 147-column sector before any additional physical
sections are included. This is not an assertion that PH, trace, or auxiliary
contributions are absent in an unrestricted formulation.

The repaired 57-column q1 gravitino export has degree-16 source masks. It
belongs to the preceding row, together with q1 Ph raising and q0 Ph torsion.
Its export repair remains valid, but it is not the missing q2 operand.

**No complete coupled residual or coupled rank is available.**

## Category and limits

- Intended coefficient field: Q(i), with polynomial momentum dependence and
  local differential operators. No inverse momentum is introduced here.
- Current computation: three finite-field residue lanes, each with real and
  imaginary parts, at the pinned physical null momentum p=e0+e1.
- Current source coverage: 56 archive intervals, each a specified degree-16
  exterior mask and free source spinor. This is not all exterior masks.
- The input curl factors have separately pinned inverse provenance. This run
  computes their modular Q_F images; it does not reconstruct rational output
  coefficients or establish a new characteristic-zero identity.

## Coordinates and columns

For the repaired operand, a row is the tuple

```
(exterior_mask, source_free_spinor, derivative_spinor, riemann_pair_pair)
```

The last two fields combine as `coordinate = derivative_spinor * 3025 + r`,
where `0 <= coordinate < 96800`. Both antisymmetric index pairs use the pinned
11D component ordering. The packed 64-bit key is

```
(0xE << 60) | (exterior_mask << 22) | (source_free_spinor << 17) | coordinate
```

Bits 0..16, 17..21, and 22..53 are disjoint. Bits 54..59 are unused. The
payload magic/version is `Q2GRB2`/2 and must not be read as `Q1PCRB1`/1.

The 57 q1 Ppsi columns map as follows:

| Identifier | Range |
| --- | --- |
| Historical PA/Ppsi archive column | 30..86 |
| Frozen candidate ordinal | 794..850 |
| q1 direct-sum coefficient column | 88..144 |

The q1 direct-sum order is PH44, Ph14, PA30, Ppsi57. The q2 order is
PH77, Ph24, PA49, Ppsi109. These inventories do not establish the cross-grade
operator bindings. Keep grade and block identifiers separate. Their summed inventory widths
do not define a composable matrix.

## Required composition gates

1. Use Sym2 momentum recouplers for q2 Ph, not the historical Sym3 tables.
2. Bind all 24 source descendants to complete intermediate frames and the
   physical momentum convention. Basis words without their normalization and
   dualization are insufficient.
3. Include q1 Ph torsion and q2 Ppsi target action, with explicit relative
   signs, denominator factors, spinor conventions and common row keys.
4. Declare any PH, trace, auxiliary, or gauge-section restrictions. Unknown
   maps must not be filled with zero.
5. Verify equivalences and source relations under the actual residual before
   taking any quotient.
6. Compute rank only after complete contributing columns are bound. A bounded
   row restriction can exclude a candidate span; survival needs full coverage.

See `adynkra-11d-ph24-degree-correction-20260910.md` for this run's factors,
calibration checks, and remaining source-assembly requirements.

## Correctness defects found and repaired

The old `common_parent_q1_ppsi_pref_curl_export_cuda.cu` shared by the all-column
batch had two independent defects in the derivative-Riemann export:

1. `make_entries` allocated 11 low bits even for an output dimension of 96800.
   The output coordinate overlapped the free spinor and exterior mask fields.
2. `qf_apply` used only the sign of the frozen operator coefficient. The frozen
   operator contains 2320 terms with magnitude other than one.

The new producer rebuilds from the unchanged, content-bound **curl** entries,
whose 1760-coordinate domain fits the old 11-bit encoding. It never attempts
to invert the lossy old derivative-Riemann keys.

Across all 56 intervals the new run produced:

- 608704 repaired derivative-Riemann entries;
- 3921 duplicate old keys and 4373 old key-order descents;
- 57768 changed residue coordinates from restoring coefficient magnitudes;
- zero support-coordinate changes;
- zero independent GPU scatter comparison residuals;
- zero mismatches when separately reproducing the old sign-only arithmetic.

These findings supersede acceptance of the old derivative-Riemann export as a
correct coupled operand. They do not invalidate the frozen Q_F operator itself,
the pre-F curl entries, or the independent pD16 projector completion audit.
No claim is made here about every downstream historical consumer; audit those
bindings before reusing their conclusions.

## Implementation, optimization, and replay

- Producer: `cuda/q2_graviton_qf_row_repair.cu`.
- Content-binding runner: `scripts/run_q2_graviton_row_repair.py`.
- Negative tests: `scripts/test_q2_graviton_row_repair.py`.
- Batch receipt: `results/q2_graviton_row_repair_v1/report.json`.
- CPU role: file integrity, metadata, process control, and serialization only.
- GPU role: coefficient validation, sparse indexing, all 57-column arithmetic,
  independent replay, packing, and collision detection.

The production kernel gathers by output, reuses the resident operator across
all 57 columns, and avoids coefficient scatter atomics. Blocks of 128, 256,
and 512 threads were measured with CUDA events after warmup. Block 128 won on
all 56 intervals. The median kernel speedup over the separately implemented
GPU scatter reference was 5.36x. This is a kernel comparison, not a 5.36x claim
about the prior complete workflow or a proof of globally optimal performance.

The 56-interval validation and repair took 11.58 seconds including process
startup, provenance integrity checks, validation, tuning trials, and output.
All output payload hashes were checked again after retrieval. Six malformed
input tests were rejected before publishing a payload.

Existing frozen inputs and old reports were preserved. No unrelated workload
was stopped and no new long-running mathematical search was launched.
