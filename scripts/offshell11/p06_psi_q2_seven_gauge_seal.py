#!/usr/bin/env python3
"""Seal both seven-column pure-gauge source kernels and GPU modes."""

import hashlib
import json
from pathlib import Path


root = Path(__file__).resolve().parents[2]
base = root / "docs/11d-offshell-work/P06"
run = base / "psi-gauge-active-q2-stream-v1"
plus = json.loads((run / "seven-column-rank.json").read_text())
opposite = json.loads((run / "opposite-seven-column-rank.json").read_text())
assert plus["columns"] == opposite["columns"] == [
    "q0-1", "q0-2", "q0-3", "q1-symmetric", "spinor", "q2-30001-1", "q2-30001-2"
]
assert plus["q1_symmetric_relative_to_q2_spinor_Fhat"] == 1
assert opposite["q1_symmetric_relative_to_q2_spinor_Fhat"] == 1
checks = {}
for branch in ("C_plus", "C_minus"):
    a = plus["branch_ranks"][branch]
    b = opposite["branch_ranks"][branch]
    assert a["rank_by_prefix"] == b["rank_by_prefix"] == [2, 3, 5]
    assert a["nullity"] == b["nullity"] == 2
    assert a["integer_kernel_basis"] == b["integer_kernel_basis"]
    assert a["kernel_row_checks"] == b["kernel_row_checks"] == [58730, 58730]
    checks[branch] = {"rank": 5, "nullity": 2, "integer_kernel_basis": a["integer_kernel_basis"]}

inputs = [
    root / "cuda/p06_psi_gauge_active_stream_v1.cu",
    root / "cuda/primitive_scalar_pbw_rectangular_v1.cuh",
    root / "scripts/offshell11/p06_psi_gauge_active_split_q0.py",
    root / "scripts/offshell11/p06_psi_gauge_active_opposite_export.py",
    root / "scripts/offshell11/p06_psi_gauge_active_stream_rank.py",
    base / "actual-image-psi-gauge-opposite-transport.json",
    base / "actual-image-psi-q2-theta21-30001-gauge-sources.json",
    run / "seven-column-rank.json",
    run / "opposite-seven-column-rank.json",
]
for prefix in ("", "opposite-"):
    for copy in (1, 2):
        stem = f"{prefix}q2-30001-{copy}"
        binaries = []
        reports = []
        for mode in ("", "-replay", "-memcheck", "-synccheck"):
            binary = run / f"{stem}{mode}.bin"
            report = run / f"{stem}{mode}.json"
            inputs += [binary, report]
            binaries.append(binary.read_bytes())
            reports.append(report.read_bytes())
        assert len(set(binaries)) == len(set(reports)) == 1
        report = json.loads(reports[0])
        assert report["passed"] and report["source_grade"] == 21
        assert report["target_weight"] == [1, 1, 1, 1, -1 if prefix else 1]
        assert report["image_nonzero"] == 0
        assert report["membership_nonzero"] == [0, 0, 58368]
        for mode in ("memcheck", "synccheck"):
            log = run / f"{stem}-{mode}.log"
            assert "ERROR SUMMARY: 0 errors" in log.read_text()
            inputs.append(log)

seal = {
    "schema": "p06-psi-q2-seven-gauge-kernel-seal-v1",
    "passed": True,
    "checks": checks,
    "chiralities": ["16_plus", "16_minus"],
    "q2_30001_gpu_modes": 4,
    "q2_30001_sanitizer_errors": 0,
    "input_sha256": {str(path.relative_to(root)): hashlib.sha256(path.read_bytes()).hexdigest() for path in inputs},
    "scope": "Exact p=z pure-gauge Fhat/M_sigma/N_old kernel in all seven gauge-active q<=2 source columns, for both gauge chiralities. Full transverse field membership and complete q<=2 source-map retention remain separate.",
}
target = run / "seven-gauge-seal.json"
target.write_text(json.dumps(seal, indent=2, sort_keys=True) + "\n")
print(hashlib.sha256(target.read_bytes()).hexdigest())
