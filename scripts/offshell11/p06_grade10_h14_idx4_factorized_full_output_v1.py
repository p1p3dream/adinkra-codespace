#!/usr/bin/env python3
"""Unfiltered full-PBW outputs on bounded inputs from factorized h14 unit source."""

import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_grade10_h14_idx4_full_output_stream_v1 import full_pbw, output_hash, read


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
UNIT_RECEIPT = BASE / "actual-image-curvature-fourform-grade10-h14-idx4-factorized-unit-v1.json"
OUT = BASE / "actual-image-curvature-fourform-grade10-h14-idx4-factorized-full-output-v1.json"
INPUTS = (0, 1, 2452, 27031, 54817)
CANARIES = {(2452, 1641): 14706278400,
            (27031, 5739): 285474816000,
            (54817, 26898): 27682406400}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    unit_receipt = json.loads(UNIT_RECEIPT.read_text())
    assert unit_receipt["passed"]
    unit_path = ROOT / unit_receipt["unit_payload"]
    assert sha(unit_path) == unit_receipt["unit_payload_sha256"]
    unit = read(unit_path)
    assert len(unit) == unit_receipt["unit_support"] == 1363248
    prepared = fock.terms(sorted(unit.items()))
    pbw = fock.load_pbw()
    inverse = {state: index for index, state in enumerate(pbw[0])}
    assert len(inverse) == 65536
    entries = []
    for input_state in INPUTS:
        right = right_q.right_charge_input(input_state)
        after = defaultdict(int)
        for state, factor in right.items():
            for output_state, value in fock.source_action(state, prepared).items():
                after[output_state] += factor * value
        after = {state: value for state, value in after.items() if value}
        full = full_pbw(after, pbw, inverse)
        for (canary_input, canary_output), expected in CANARIES.items():
            if canary_input == input_state:
                assert full.get(canary_output, 0) == expected, (input_state, canary_output, full.get(canary_output))
        charges = Counter(abs(fock.charge(state)) for state in full)
        entry = {
            "input": input_state,
            "right_q": sorted(right.items()),
            "after_t_nonzero": len(after),
            "all_output_nonzero": len(full),
            "all_output_sha256": output_hash(full),
            "absolute_charge_histogram": {str(key): value for key, value in sorted(charges.items())},
            "known_row_canaries": [[out, full.get(out, 0)] for (inp, out) in CANARIES if inp == input_state],
            "largest_output_cells": [[state, value] for state, value in sorted(full.items(),
                                                                                key=lambda kv: (-abs(kv[1]), kv[0]))[:24]],
        }
        entries.append(entry)
        print(input_state, len(after), len(full), entry["absolute_charge_histogram"], flush=True)
    report = {
        "schema": "p06-grade10-h14-idx4-factorized-full-output-v1",
        "passed": True,
        "source_index": 4,
        "sampled_inputs": list(INPUTS),
        "entries": entries,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (UNIT_RECEIPT, unit_path, fock.PBW)},
        "scope": "Bounded exact unfiltered full-PBW Fhat*T*right-Q output stream on five literal inputs from one h14 source index4. All output Fock charges are included. Three known literal target cells are exact positive canaries. This is not the selected11 full target map, ambient correction quotient, or selector exclusion.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
