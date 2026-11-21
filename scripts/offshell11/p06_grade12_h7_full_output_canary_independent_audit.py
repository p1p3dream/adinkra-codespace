#!/usr/bin/env python3
"""Independent full-PBW h7 countercanary outside the charge-six target."""
from __future__ import annotations

import hashlib
import json
from collections import defaultdict
from pathlib import Path

import p06_grade24_h3_f1_probe as fock
from p06_grade12_h5_post_h13_target_independent_audit import local_options, read_payload, transform
from p06_grade14_h4_three_source_independent_audit import word_action

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
MANIFEST = P06 / "actual-image-curvature-fourform-grade12-h7-twelve-source-manifest.json"
OPTIONS = P06 / "actual-image-curvature-fourform-grade12-h7-inverse-dual-options.bin"
CHARGE_SIX = P06 / "actual-image-curvature-fourform-grade12-h7-post-h5-global-target-independent-audit.json"
PRIMARY = P06 / "actual-image-curvature-fourform-grade12-h7-post-h9-full-output-countercanary.json"
OUT = P06 / "actual-image-curvature-fourform-grade12-h7-full-output-canary-independent-audit.json"
NAMES = ("q2-theta16-00010", "q4-theta20-00010", "q6-theta24-00010", "q8-theta28-00010")
MULTIPLIERS = (-946183, 4 * 19464336, 16 * -428215392, 64 * 14844800256)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    manifest = json.loads(MANIFEST.read_text())
    old = json.loads(CHARGE_SIX.read_text())
    assert manifest["passed"] and old["passed"]
    entries = {entry["name"]: entry for entry in manifest["entries"]}
    assert len(entries) == 12
    expected = old["branches"]["plus"][0]["active_source_coordinates"]
    assert [expected[n] for n in NAMES] == [-946183, 19464336, -428215392, 14844800256]

    # Right Q=c_0-c_16 sends the vacuum only to split ket 32768, with -1.
    right = defaultdict(int)
    for generator, sign in ((0, 1), (16, -1)):
        factor, state = fock.generator_action(generator, 0)
        if factor:
            right[state] += sign * factor
    assert dict(right) == {32768: -1}

    states, starts, sizes, offsets, matrix = fock.load_pbw()
    inverse = {state: i for i, state in enumerate(states)}
    assert len(inverse) == 65536
    output = 32771
    output_index = inverse[output]
    assert fock.charge(output) == -1
    reverse_row = []
    for j in range(sizes[output_index]):
        numerator = matrix[offsets[output_index] + j]
        assert numerator % 256 == 0
        factor = numerator // 256 + (660 if j == output_index - starts[output_index] else 0)
        if factor:
            reverse_row.append((states[starts[output_index] + j], factor))
    assert reverse_row == [(32771, 660)]
    options = local_options(OPTIONS)
    entries_report = []
    primitive = 0
    input_hashes = {str(p.relative_to(ROOT)): sha(p) for p in (MANIFEST, OPTIONS, CHARGE_SIX, fock.PBW, PRIMARY)}
    for name, multiplier in zip(NAMES, MULTIPLIERS):
        entry = entries[name]
        path = ROOT / entry["payload"]
        assert sha(path) == entry["payload_sha256"]
        input_hashes[str(path.relative_to(ROOT))] = sha(path)
        split = read_payload(path, entry["payload_magic"].encode())
        unit, _ = transform(split, options)
        action = defaultdict(int)
        contributions = []
        for mask, coefficient in unit.items():
            factor, middle = word_action(mask, 32768)
            if factor:
                action[middle] += coefficient * factor
                contributions.append((mask, coefficient, factor, middle))
        action = {middle: value for middle, value in action.items() if value}
        assert len(action) == 1 and 32771 in action
        middle_index = inverse[32771]
        assert starts[middle_index] == starts[output_index]
        column = middle_index - starts[middle_index]
        numerator = matrix[offsets[output_index] + column]
        assert numerator % 256 == 0
        fhat_factor = numerator // 256 + 660
        assert fhat_factor == 660
        value = action[32771] * fhat_factor
        primitive += multiplier * value
        entries_report.append({"name": name, "split_support": len(split), "unit_support": len(unit),
                               "nonzero_unit_word_actions": len(contributions),
                               "intermediate_support": len(action), "middle_state": 32771,
                               "middle_coefficient": action[32771], "fhat_row_factor": fhat_factor,
                               "primitive_output_coefficient_before_right_q": value,
                               "common_256_multiplier": multiplier,
                               "first_contributing_unit_word": list(contributions[0])})
    assert primitive == -83816391471267840
    full = -primitive
    assert full == 83816391471267840

    # A one-coefficient mutation in the q8 unit source changes this full-output
    # cell. The same row was zero only after charge-six output projection.
    q8 = entries_report[-1]
    mutation_delta = -MULTIPLIERS[-1] * q8["fhat_row_factor"] * q8["first_contributing_unit_word"][2]
    assert mutation_delta != 0
    primary = json.loads(PRIMARY.read_text())
    assert primary["passed"] and primary["full_output_target_cell"] == full
    assert primary["complete_fhat_reverse_row"] == [[32771, 660]]
    assert [entry["raw_fhat_t_right_q_cell"] for entry in primary["entries"]] == [-x["primitive_output_coefficient_before_right_q"] for x in entries_report]
    assert [entry["source_coefficient_common_256_scale"] for entry in primary["entries"]] == list(MULTIPLIERS)
    report = {"schema": "p06-grade12-h7-full-output-canary-independent-audit-v1",
              "passed": True, "source_basis": "post-h5 plus basis0",
              "literal_unit_input": 0, "right_q_result": {"32768": -1},
              "full_fhat_output": output, "full_fhat_output_charge": -1,
              "complete_fhat_reverse_row": reverse_row,
              "per_source": entries_report,
              "combined_full_output_coefficient_common_256_scale": full,
              "one_unit_record_mutation_nonzero_delta": mutation_delta,
              "scope": "Exact full-PBW output canary on one input/output. It disproves promotion of the charge-six projected h7 target identity to a full-Fhat identity. Ambient h6 correction and selector compatibility remain untested here.",
              "input_sha256": input_hashes}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
