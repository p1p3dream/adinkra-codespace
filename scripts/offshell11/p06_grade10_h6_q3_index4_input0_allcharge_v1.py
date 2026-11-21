#!/usr/bin/env python3
"""Full all-charge h6 target stream for the first primitive q3 source at input zero."""
from __future__ import annotations

from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path
import struct

import numpy as np

import p06_grade24_h3_f1_probe as fock
from p06_grade14_h8_q1_dual_target_probe import read
from p06_grade16_aux_hook_independent_audit import reconstruct
from p06_grade18_hook_common_parameter_jets import formal_from_theta
from p06_psi_gamma_traceless_highest import source_step
from p06_grade12_h15_h17_pair_rotor_independent_audit import selected_radical
from p06_grade10_selected8_h4_fulloutput_independent_v1 import factorized_unit_numerator


ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
SOURCE = P06 / "actual-image-curvature-fourform-grade10-q3-theta16-primitive-sources.json"
CANARY = P06 / "actual-image-curvature-fourform-grade10-q3-theta16-h6-nonzero-independent-audit-v1.json"
OUT = P06 / "actual-image-curvature-fourform-grade10-h6-q3-index4-input0-allcharge-v1.json"


def sha(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def main() -> None:
    assert not OUT.exists()
    receipt, canary = (json.loads(path.read_text()) for path in (SOURCE, CANARY))
    assert receipt["passed"] and canary["passed"]
    entry = receipt["entries"][0]
    path = ROOT / entry["payload"]
    assert sha(path) == entry["payload_sha256"]
    cyclic = read(path, b"P06PSGH1")
    theta = reconstruct(cyclic, 16, -1)
    for root in (2, 1, 0):
        theta = source_step(theta, root, False)
    formal = formal_from_theta(theta, 16)
    assert len(formal) == 412060
    raw = fock.GAMMA.read_bytes()
    gamma = np.frombuffer(raw, dtype="<i2", count=11 * 32 * 32, offset=72).astype(np.int64).reshape(11, 32, 32)
    h = np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1] + gamma[6])
    signs = []
    for i in range(16):
        assert h[i, i] == h[16 + i, 16 + i] == 1
        assert h[i, 16 + i] == -h[16 + i, i]
        signs.append(int(h[16 + i, i]))
    split_meta, split_numerator = selected_radical(formal, 6, signs, materialize=True)
    assert split_numerator is not None
    assert all(value % 2 == 0 for value in split_numerator.values())
    split = {mask: value // 2 for mask, value in split_numerator.items() if value}
    witness = canary["witness_split_mask"]
    assert split.get(witness) == canary["witness_N6_common_A_prime_coefficient"]
    local = [(int(h[i, i]), int(h[i, 16 + i]), int(h[16 + i, i]), int(h[16 + i, 16 + i]))
             for i in range(16)]
    unit, unit_pair_groups = factorized_unit_numerator(split, local)
    assert unit
    after = defaultdict(int)
    items = iter(unit.items())
    while batch := list(__import__("itertools").islice(items, 100000)):
        for state, value in fock.source_action(32768, fock.terms(batch)).items():
            after[state] += value
    after = {state: value for state, value in after.items() if value}
    states, starts, sizes, offsets, matrix = fock.load_pbw()
    target = defaultdict(int)
    inverse = {state: index for index, state in enumerate(states)}
    for state, value in after.items():
        index = inverse[state]
        for j in range(sizes[index]):
            out_index = starts[index] + j
            raw_value = matrix[offsets[index] + j]
            assert raw_value % 256 == 0
            fhat = raw_value // 256 + (660 if index == out_index else 0)
            if fhat:
                target[states[out_index]] -= value * fhat
    assert all(value % 256 == 0 for value in target.values())
    target = {state: value // 256 for state, value in target.items() if value}
    # The old single-stage h6 dual probe omitted the split-to-unit rotor.
    # Its row-zero assertion is not a valid control for this two-stage map.
    assert target.get(578, 0) != 0
    result = {
        "schema": "p06-grade10-h6-q3-index4-input0-allcharge-v1",
        "passed": True,
        "source_index": 4,
        "source_name": entry["name"],
        "input_state": 0,
        "right_q_state_and_coefficient": [32768, -1],
        "formal_terms": len(formal),
        "split_meta": split_meta,
        "normalized_split_terms": len(split),
        "unit_terms": len(unit),
        "unit_pair_groups": unit_pair_groups,
        "after_t_nonzero": len(after),
        "full_fhat_output_nonzero": len(target),
        "old_one_stage_dual_row_0_578_is_not_a_valid_two_stage_canary": True,
        "full_fhat_outputs": [[state, value] for state, value in sorted(target.items())],
        "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in (SOURCE, CANARY, path, fock.GAMMA, fock.PBW)},
        "scope": "One primitive q3 height-six source and input zero only, complete all-output-charge Fhat map after exact filtered radical and unit rotors. Other source columns, Fock inputs, and ambient correction quotient remain open.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT), len(target), flush=True)


if __name__ == "__main__":
    main()
