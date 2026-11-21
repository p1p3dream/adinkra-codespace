#!/usr/bin/env python3
"""Independent all-mask cyclic audit of both theta18 00100 lines."""
from __future__ import annotations
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "scripts/offshell11"))
from generate_level18_direct_kernels import half_groups, highest, weight_basis
from p06_psi_gamma_traceless_highest import source_step
from p06_grade12_q1_q2_cyclic_independent_audit import archive_state, read_payload, sha, transport

BASE = ROOT / "docs/11d-offshell-work/P06"
PRIMARY = BASE / "actual-image-curvature-fourform-grade12-q3-theta18-00100-copies.json"
OUT = BASE / "actual-image-curvature-fourform-grade12-q3-theta18-00100-independent-audit.json"


def main():
    receipt = json.loads(PRIMARY.read_text())
    basis = weight_basis(18, highest("00100"), half_groups(0), half_groups(16))
    assert len(basis) == receipt["source_weight_basis_columns"]
    payloads = []
    for copy in (1, 2):
        source = archive_state(18, "00100", copy, basis)
        assert all(not source_step(source, root, True) for root in range(5))
        payload, phases = transport(source, 18)
        path = BASE / f"actual-image-curvature-fourform-grade12-q3-theta18-00100-copy{copy}-longitudinal.bin"
        assert payload == read_payload(path)
        assert sha(path) == receipt["entries"][copy - 1]["payload_sha256"]
        assert phases == receipt["entries"][copy - 1]["cyclic_phase"] == [-1]
        payloads.append(payload)
    geometric = read_payload(BASE / "actual-image-curvature-fourform-grade12-q3-theta18-00100-longitudinal.bin")
    assert geometric == {m: 8*v for m, v in payloads[1].items()}
    witness = next(m for m in sorted(payloads[0]) if m not in payloads[1])
    assert [witness, payloads[0][witness]] == receipt["independence_witness_cuda"]
    result = {"schema": "p06-grade12-q3-00100-cyclic-independent-audit-v1", "passed": True,
              "primary_sha256": sha(PRIMARY), "supports": list(map(len, payloads)),
              "formal_degree": 14, "cyclic_phase": [-1],
              "geometric_copy": 2, "geometric_ratio": 8,
              "independence_witness_cuda": [witness, payloads[0][witness]],
              "scope": "All archive coefficients, highest checks, cyclic bridge and binary ABI for both theta18 00100 lines. Source relation is s times q1 only at normalized nonnull p; null jets, constraints and selector remain open."}
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), list(map(len, payloads)))


if __name__ == "__main__":
    main()
