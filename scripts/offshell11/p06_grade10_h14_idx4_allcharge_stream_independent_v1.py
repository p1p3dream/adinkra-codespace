#!/usr/bin/env python3
"""Independent byte/cell audit of one all-charge h14 source stream."""

import hashlib
import json
import struct
from pathlib import Path

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
FACT = BASE / "actual-image-curvature-fourform-grade10-h14-idx4-factorized-full-output-v1.json"
NATIVE = BASE / "actual-image-curvature-fourform-grade10-h14-idx4-full-output-stream-v1.json"
FACT_UNIT = BASE / "actual-image-curvature-fourform-grade10-h14-idx4-factorized-unit-v1.bin"
NATIVE_UNIT = BASE / "actual-image-curvature-fourform-grade10-h14-idx4-unit-v1.bin"
CROSS = BASE / "actual-image-curvature-fourform-grade10-h14-idx4-all-charge-crosscheck-v1.json"
OUT = BASE / "actual-image-curvature-fourform-grade10-h14-idx4-allcharge-stream-independent-v1.json"


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def reverse_pbw(output, pbw):
    states, starts, sizes, offsets, matrix = pbw
    target = states.index(output)
    result = []
    for index in range(len(states)):
        for shift in range(sizes[index]):
            if starts[index] + shift != target:
                continue
            raw = matrix[offsets[index] + shift]
            assert raw % 256 == 0
            value = raw // 256 + (660 if index == target else 0)
            if value:
                result.append((states[index], value))
    return result


def main():
    assert not OUT.exists()
    fact, native, cross = [json.loads(path.read_text()) for path in (FACT, NATIVE, CROSS)]
    assert all(d["passed"] for d in (fact, native, cross))
    assert fact["sampled_inputs"] == native["sampled_inputs"] == [0, 1, 2452, 27031, 54817]
    assert sha(FACT_UNIT) == sha(NATIVE_UNIT) == native["unit_payload_sha256"]
    assert sha(FACT_UNIT) == cross["byte_identical_unit_sha256"]
    for left, right, item in zip(fact["entries"], native["entries"], cross["entries"]):
        for key in ("input", "right_q", "after_t_nonzero", "all_output_nonzero",
                    "all_output_sha256", "absolute_charge_histogram", "largest_output_cells"):
            assert left[key] == right[key]
            if key in item:
                assert left[key] == item[key]
        assert sum(left["absolute_charge_histogram"].values()) == left["all_output_nonzero"]
        assert all([state, value] in left["largest_output_cells"]
                   for state, value in left["known_row_canaries"])
    assert [e["all_output_nonzero"] for e in fact["entries"]] == [9, 46, 94, 5, 124]

    # Recompute one literal full-PBW output using direct Chevalley action on each
    # source word, not the producer's compiled ann/cre/parity term evaluator.
    input_state, output_state = 2452, 1641
    right = right_q.right_charge_input(input_state)
    assert right == {35220: 1}
    pbw = fock.load_pbw()
    reverse = reverse_pbw(output_state, pbw)
    assert reverse == [(1641, 660), (2454, -660)]
    blob = FACT_UNIT.read_bytes()
    assert blob[:8] == b"P06F14O1"
    count = struct.unpack_from("<I", blob, 8)[0]
    assert count == 1363248 and len(blob) == 12 + 12 * count
    needed = {state: 0 for state, _ in reverse}
    hits = 0
    mutation_delta = None
    for index in range(count):
        mask, value = struct.unpack_from("<Iq", blob, 12 + 12 * index)
        coefficient, state = fock.direct_term_action(mask, 35220)
        if coefficient and state in needed:
            needed[state] += value * coefficient
            hits += 1
            if mutation_delta is None:
                mutation_delta = coefficient * next(v for s, v in reverse if s == state)
    direct_value = sum(needed[state] * factor for state, factor in reverse)
    assert direct_value == 14706278400
    assert mutation_delta
    assert [1641, direct_value] in fact["entries"][2]["known_row_canaries"]
    report = {
        "schema": "p06-grade10-h14-idx4-allcharge-stream-independent-v1",
        "passed": True,
        "source_index": 4,
        "sampled_inputs": fact["sampled_inputs"],
        "all_charge_output_counts": [e["all_output_nonzero"] for e in fact["entries"]],
        "unit_support": count,
        "byte_identical_unit_sha256": sha(FACT_UNIT),
        "direct_chevalley_canary": {"input": input_state, "output": output_state,
                                     "right_q": sorted(right.items()), "reverse_pbw": reverse,
                                     "intermediate_values": sorted(needed.items()),
                                     "source_word_hits": hits, "full_output": direct_value,
                                     "one_record_plus_one_mutation_delta": mutation_delta},
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                          (FACT, NATIVE, FACT_UNIT, NATIVE_UNIT, CROSS, fock.PBW)},
        "scope": "One h14 source channel, two independent unit exterior rotor implementations, identical all-charge full-PBW output hashes on five literal inputs, and one independently evaluated direct-Chevalley literal cell with mutation. Not an all-input selected11 rank, ambient correction quotient, or selector result.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
