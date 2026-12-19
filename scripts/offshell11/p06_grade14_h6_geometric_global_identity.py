#!/usr/bin/env python3
"""Complete Fock-column test of the candidate grade-14 h6 geometric identity."""
from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
TARGET = P06 / "actual-image-curvature-fourform-grade14-h6-six-source-target-rank.json"
OUT = P06 / "actual-image-curvature-fourform-grade14-h6-geometric-global-identity.json"
NAMES = ("q2-theta18-00010", "q4-theta22-00010", "q6-theta26-00010", "q8-theta30-00010")
SCALES = (128, 32, 8, 2)
COEFFICIENTS = (-1, 36, -1584, 192192)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    target = json.loads(TARGET.read_text())
    assert target["passed"] and target["sampled_raw_target_rank"] == 5
    combined = {}
    inputs = []
    q8_unit = {}
    for name, scale, factor in zip(NAMES, SCALES, COEFFICIENTS):
        path = P06 / f"actual-image-curvature-fourform-grade14-{name}-h6-forward-numerator.bin"
        blob = path.read_bytes()
        assert blob[:8] == b"P06F14O1"
        count = struct.unpack_from("<I", blob, 8)[0]
        assert len(blob) == 12 + 12 * count
        for i in range(count):
            mask, value = struct.unpack_from("<Iq", blob, 12 + 12 * i)
            assert value % scale == 0
            unit_value = value // scale
            combined[mask] = combined.get(mask, 0) + factor * unit_value
            if name == "q8-theta30-00010":
                q8_unit[mask] = unit_value
        inputs.append({"name": name, "numerator_sha256": sha(path), "scale": scale, "coefficient": factor})
    combined = {m: v for m, v in combined.items() if v}
    prepared = fock.terms(sorted(combined.items()))
    pbw = fock.load_pbw()
    inverse = {state: i for i, state in enumerate(pbw[0])}
    nonzero_columns = []
    right_nonzero = 0
    after_nonzero = 0
    max_after_support = 0
    for inp in range(1 << 16):
        right = right_q.right_charge_input(inp)
        if right:
            right_nonzero += 1
        after = {}
        for state, factor in right.items():
            for target_state, value in fock.source_action(state, prepared).items():
                after[target_state] = after.get(target_state, 0) + factor * value
        after = {k: v for k, v in after.items() if v}
        if after:
            after_nonzero += 1
            max_after_support = max(max_after_support, len(after))
        image, _ = right_q.left_f_after_t(after, pbw, inverse)
        if image:
            nonzero_columns.append({"input": inp, "support": len(image),
                                    "first_cell": list(min(image.items()))})
            break
        if inp % 4096 == 4095:
            print("scanned", inp + 1, "after_nonzero", after_nonzero, flush=True)
    assert not nonzero_columns
    assert after_nonzero == 36774
    # Alter the q8 coefficient by one and recompute the selected row directly.
    mutated = dict(combined)
    for mask, value in q8_unit.items():
        mutated[mask] = mutated.get(mask, 0) + value
    mutated_prepared = fock.terms(sorted((m, v) for m, v in mutated.items() if v))
    after = {}
    for state, factor in right_q.right_charge_input(54817).items():
        for target_state, value in fock.source_action(state, mutated_prepared).items():
            after[target_state] = after.get(target_state, 0) + factor * value
    after = {k: v for k, v in after.items() if v}
    mutated_image, _ = right_q.left_f_after_t(after, pbw, inverse)
    assert mutated_image.get(26898, 0) == -10560
    receipt = {"schema": "p06-grade14-h6-geometric-global-identity-v1", "passed": True,
               "coefficients": list(COEFFICIENTS), "source_names": list(NAMES),
               "combined_unit_terms": len(combined), "all_fock_columns_scanned": 1 << 16,
               "right_Q_nonzero_columns": right_nonzero, "after_T_nonzero_columns": after_nonzero,
               "max_after_T_support": max_after_support,
               "Fhat_T_rightQ_nonzero_columns": 0,
               "mutation_canary": {"change": "q8 coefficient +1", "input": 54817,
                                   "output": 26898, "observed_nonzero_value": -10560},
               "inputs": inputs,
               "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in (TARGET, fock.PBW, fock.GAMMA)},
               "scope": "Exact all-65,536-column Fhat*T*right-Q identity for the four h6 geometric source blocks on common A'. It is a target identity only; it does not prove equality of source maps or selector compatibility of any surviving combination."}
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
