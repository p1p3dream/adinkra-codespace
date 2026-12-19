#!/usr/bin/env python3
"""Seal the exact q<=2 generic-nonnull gravitino component bridge."""

import hashlib
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
STREAM = BASE / "psi-transverse-144-stream-v1"
rank_path = STREAM / "full320-rank.json"
rank = json.loads(rank_path.read_text())
audit_path = BASE / "actual-image-psi-q2-full320-independent-audit.json"
audit = json.loads(audit_path.read_text())
assert rank["passed"] and audit["passed"]
inputs = [
    rank_path, audit_path,
    BASE / "actual-image-psi-q2-theta21-01001-144plus.bin",
    BASE / "actual-image-psi-q2-theta21-01001-144minus.bin",
    BASE / "actual-image-psi-q2-theta21-01001-144plus-mutation.bin",
    ROOT / "cuda/p06_psi_transverse_144_stream_v1.cu",
    ROOT / "scripts/offshell11/p06_psi_q2_full320_rank.py",
    ROOT / "scripts/offshell11/p06_psi_q2_theta21_01001_144_lift.py",
    ROOT / "scripts/offshell11/p06_psi_q2_inert_abstract_144.py",
]
checks = {}
for chirality in ("plus", "minus"):
    stem = f"{chirality}-q2-01001"
    blobs = []
    reports = []
    for mode in ("", "-replay", "-memcheck", "-synccheck"):
        binary = STREAM / f"{stem}{mode}.bin"
        report = STREAM / f"{stem}{mode}.json"
        inputs.extend((binary, report))
        blobs.append(binary.read_bytes())
        reports.append(report.read_bytes())
    assert len(set(blobs)) == len(set(reports)) == 1
    stats = json.loads(reports[0])
    assert stats["passed"] and stats["matrix_cells"] == 1555174
    assert stats["membership_nonzero"] == [0, 0, 54526]
    assert stats["image_nonzero"] == 335
    for mode in ("memcheck", "synccheck"):
        log = STREAM / f"{stem}-{mode}.log"
        assert "ERROR SUMMARY: 0 errors" in log.read_text()
        inputs.append(log)
    checks[chirality] = {
        "four_mode_binary_sha256": hashlib.sha256(blobs[0]).hexdigest(),
        "four_mode_report_sha256": hashlib.sha256(reports[0]).hexdigest(),
        "source_membership_nonzero": stats["membership_nonzero"],
        "Fhat_nonzero": stats["image_nonzero"],
    }
    for branch in ("C_plus", "C_minus"):
        result = rank["results"][chirality][branch]
        assert result["M_sigma_combined_nonzero"] == 0
        assert result["N_old_combined_nonzero"] == 0
        assert result["N_old_cells_checked"] == 54526
        assert result["Fhat_nonzero"] == 8791

mutation_json = STREAM / "plus-q2-01001-mutation.json"
mutation_bin = STREAM / "plus-q2-01001-mutation.bin"
inputs.extend((mutation_json, mutation_bin))
mutated = json.loads(mutation_json.read_text())
assert mutated["passed"] and mutated["membership_nonzero"] == [0, 0, 56118]
assert mutated["membership_first_cell"][2] == 5163
assert mutated["membership_first_value"][2] == 1040
assert mutated["image_nonzero"] == 335

seal = {
    "schema": "p06-psi-q2-generic-nonnull-full320-seal-v1",
    "passed": True,
    "four_mode_checks": checks,
    "mutation": {
        "source_coefficient_change": "first source coefficient -432 to -431 on 144+ q2 01001",
        "N_old_nonzero_original": 54526,
        "N_old_nonzero_mutated": 56118,
        "N_old_mutated_first_cell": 5163,
        "N_old_mutated_first_value": 1040,
    },
    "full320_rank_sha256": hashlib.sha256(rank_path.read_bytes()).hexdigest(),
    "independent_audit_sha256": hashlib.sha256(audit_path.read_bytes()).hexdigest(),
    "input_sha256": {str(path.relative_to(ROOT)): hashlib.sha256(path.read_bytes()).hexdigest() for path in inputs},
    "scope": "Full q<=2 generic-nonnull old gravitino gauge-quotient injection into Fhat(C_sigma), conditional only on the stated local homogeneous scalar-source category. Exact at p=z with Spin10 highest and polynomial Lorentz covariance. No SUSY chain-map, null physical128, off-shell closure, or irreducibility claim.",
}
target = STREAM / "full320-seal.json"
target.write_text(json.dumps(seal, indent=2, sort_keys=True) + "\n")
print(hashlib.sha256(target.read_bytes()).hexdigest())
