#!/usr/bin/env python3
"""Check physical, D-dual, and Fock-label joins for the strict K9 source."""

from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

import numpy as np

import vector_grade14_transverse_scalar_coordinate_charge_dual as cd


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/direct_splitting_vector_spinor320_k9n1_20261031"
PHYS = ROOT / "results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    gamma = np.array(struct.unpack_from("<11264h", cd.GAMMA.read_bytes(), 72),
                     dtype=np.int64).reshape(11, 32, 32)
    physical_blob = PHYS.read_bytes()
    physical = np.array(struct.unpack_from("<11264b", physical_blob, 16392),
                        dtype=np.int64).reshape(11, 32, 32)[2:11]
    raw = np.array(struct.unpack_from("<2048i", physical_blob, 8),
                   dtype=np.int64).reshape(32, 32, 2)
    s = (gamma[1] - gamma[6]) @ (raw[:, :, 0] + 1j * raw[:, :, 1])
    block = s[:16, 16:]
    t = np.zeros((16, 16), dtype=np.int64)
    for old, (new, sign) in enumerate(cd.charge_dual()[:16]):
        t[new, old] = sign
    assert np.array_equal(t @ t, np.eye(16))
    screen = json.loads(cd.SCREEN.read_text())["physical_to_canonical_screen"]
    transverse = np.array([sum(complex(*phase) * gamma[int(axis)]
                               for axis, phase in entry.items()) for entry in screen])
    errors = [0, 0, 0, 0]
    for r in range(9):
        for u in range(r + 1, 9):
            sl = (physical[r] @ physical[u])[16:, 16:]
            su = (transverse[r] @ transverse[u])[:16, :16]
            residuals = (su @ block - block @ sl,
                         -su.T @ block - block @ sl,
                         -su.T @ (t @ block) - (t @ block) @ sl,
                         su @ (t @ block) - (t @ block) @ sl)
            errors = [int(x + np.count_nonzero(y)) for x, y in zip(errors, residuals)]
    assert errors == [0, 640, 0, 640]

    a = np.array([[9 * (i == j) * np.eye(16, dtype=np.int64)
                   - (physical[j] @ physical[i])[16:, 16:]
                   for j in range(9)] for i in range(9)])
    expected_fock = np.einsum("ijbt,at->ijba", a, block)
    expected_dual = np.einsum("ijbt,at->ijba", a, t @ block)
    payload_path = OUT / "source.json"
    fock_path = OUT / "source-fock.json"
    for path, expected in ((payload_path, expected_dual), (fock_path, expected_fock)):
        payload = json.loads(path.read_text())
        assert len(payload["columns"]) == 9
        for i, column in enumerate(payload["columns"]):
            observed = {(physical_index, label): complex(re, im)
                        for physical_index, label, re, im in column}
            assert len(observed) == len(column) == 256
            want = {(j * 16 + beta, alpha): expected[i, j, beta, alpha]
                    for j in range(8) for beta in range(16) for alpha in range(16)
                    if expected[i, j, beta, alpha]}
            assert observed == want

    receipt_path = OUT / "receipt.json"
    producer = json.loads(receipt_path.read_text())
    assert producer["payload_sha256"] == sha(payload_path)
    assert producer["Fock_payload_sha256"] == sha(fock_path)
    assert producer["canonical_Fock_label_covariance_entry_checks"] == 746496
    report = {
        "schema": "strict320-K9-N1-label-variance-independent-audit-v1",
        "passed": True,
        "generator_pairs": 36,
        "intertwiner_nonzero_residual_counts": {
            "canonical_primal_S": errors[0],
            "canonical_dual_S": errors[1],
            "canonical_dual_TS": errors[2],
            "canonical_primal_TS": errors[3],
        },
        "D_dual_payload_columns_exactly_TS_transport": 9,
        "Fock_payload_columns_exactly_S_transport": 9,
        "conclusion": "Physical D labels are self-dual in the orthonormal physical frame. S maps them to canonical Fock primal labels. T S maps them to canonical D-dual labels, then the evaluation D-to-Fock T returns S because T squared is identity. The Fock payload must therefore use S, not T S.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (cd.GAMMA, cd.SCREEN, PHYS, payload_path, fock_path, receipt_path)},
    }
    output = OUT / "label_variance_independent_audit.json"
    output.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(output))


if __name__ == "__main__":
    main()
