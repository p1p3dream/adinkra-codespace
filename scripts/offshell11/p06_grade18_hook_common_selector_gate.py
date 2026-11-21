#!/usr/bin/env python3
"""Correct right-Q selector gates for the two grade18 regular hook lines."""
from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as base
from p06_grade20_q3_h3_selector_span import exterior_transform
from p06_grade20_q1_h3_selector_span import h3_action

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
JOIN = BASE / "actual-image-curvature-fourform-grade18-full-eight-stream-rank.json"
JETS = BASE / "actual-image-curvature-fourform-grade18-hook-common-parameter-jets.json"
N1 = BASE / "actual-image-curvature-fourform-grade22-h1-type768-nold-rank.json"
N1AUDIT = BASE / "actual-image-curvature-fourform-grade22-h1-type768-nold-independent-audit.json"
OUT = BASE / "actual-image-curvature-fourform-grade18-hook-common-selector-gate.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path: Path) -> dict[int, int]:
    blob = path.read_bytes()
    assert blob[:8] == b"P06H18J1"
    count = struct.unpack_from("<I", blob, 8)[0]
    assert len(blob) == 12 + 12 * count
    result = dict(struct.unpack_from("<Iq", blob, 12 + 12 * i) for i in range(count))
    assert len(result) == count
    return result


def main() -> None:
    join = json.loads(JOIN.read_text())
    jets = json.loads(JETS.read_text())
    n1 = json.loads(N1.read_text())
    n1audit = json.loads(N1AUDIT.read_text())
    assert join["passed"] and jets["passed"] and n1["passed"] and n1audit["passed"]
    assert n1["N1_type768_source_multiplicity"] == 1
    assert n1["dual_column_diagnostics"]["15"]["N_old_support"] == 32
    kernel = join["branches"]["plus"]["integer_kernel_basis"]
    assert len(kernel) == 5 and kernel[3][6] == 13 and kernel[4][7] == 104
    assert all(kernel[i][6] == kernel[i][7] == 0 for i in range(3))
    assert kernel[3][7] == kernel[4][6] == 0
    gb = base.GAMMA.read_bytes()
    gamma = np.frombuffer(gb, dtype="<i2", count=11 * 32 * 32,
                          offset=72).astype(np.int64).reshape(11, 32, 32)
    forward = np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1] + gamma[6])
    inverse_rotor = np.eye(32, dtype=np.int64) - gamma[0] @ (gamma[1] + gamma[6])
    assert np.array_equal(forward @ inverse_rotor, 2 * np.eye(32, dtype=np.int64))
    pbw = base.load_pbw()
    inverse = {state: index for index, state in enumerate(pbw[0])}
    results = {}
    for label, h, degree, scale, expected, mutant_mask, mutant_coeff in (
        ("q4-20010", 0, 6, 8,
         {26898: -2471040, 38433: 2471040, 31638: 617760, 46953: -617760},
         2148298752, -234),
        ("q3-20100", 2, 8, 16,
         {26898: 131788800, 38433: -131788800, 31638: -27456000, 46953: 27456000},
         2148397056, 208),
    ):
        entry = next(e for e in jets["entries"] if e["label"] == label)
        block = next(b for b in entry["blocks"] if b["height"] == h)
        assert entry["formal_degree"] == degree and block["N"] == h
        path = ROOT / block["split_payload"]
        assert sha(path) == block["split_payload_sha256"]
        split = load(path)
        assert all((mask & 65535).bit_count() == h for mask in split)
        unit = exterior_transform(split, forward, scale)
        assert unit and len(unit) == (2176 if h == 0 else 26768)
        after, output, checks = h3_action(sorted(unit.items()), pbw, inverse, 54817)
        assert output == expected and checks == len(unit)
        assert unit[mutant_mask] == mutant_coeff
        changed = dict(unit)
        changed[mutant_mask] += 1
        _, mutated, _ = h3_action(sorted(changed.items()), pbw, inverse, 54817)
        assert mutated[26898] - output[26898] == -2640
        results[label] = {
            "height": h, "formal_degree": degree, "split_source_terms": len(split),
            "unit_source_terms": len(unit), "after_T_support": len(after),
            "direct_PBW_term_checks": checks,
            "F_T_right_r_input": 54817, "F_T_right_r": [[k, v] for k, v in sorted(output.items())],
            "one_coefficient_mutation": [mutant_mask, mutant_coeff, mutant_coeff + 1, -2640],
            "split_payload_sha256": sha(path),
        }
    receipt = {
        "schema": "p06-grade18-hook-common-selector-gate-v2", "passed": False,
        "raw_target_arithmetic_passed": True,
        "valid_triangular_selector_inference": False,
        "common_parameter": jets["common_parameter"],
        "right_Q_order": "Fhat left times source T times radical right; charge numerator g0-g16 is applied to the Fock input first",
        "hook_gates": results,
        "q4_h0_consequence": "No regular source correction has height -1. The nonzero type768 h0 right-Q target forces K4=0.",
        "q3_h2_correction_contract": "UNDER REVIEW: the tested reduced-left h1/N1 type768 copy is N_old-nonzero, but the Spin9-active third Morita spectator supplies additional total-type768 corrections. K3 is not excluded by this test.",
        "remaining_span": "K0,K1,K2, the three geometric constrained lines; their h4 selector and complete h3 correction module are untested.",
        "input_sha256": {str(p.relative_to(ROOT)): sha(p)
                         for p in (JOIN, JETS, N1, N1AUDIT, base.GAMMA, base.PBW)},
        "scope": "Exact q4 h0 exclusion and q3 h2 raw target. The earlier triangular K3 exclusion is withdrawn pending triple-factor h1 correction analysis.",
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
