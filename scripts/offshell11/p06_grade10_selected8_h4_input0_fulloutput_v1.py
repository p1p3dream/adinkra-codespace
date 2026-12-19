#!/usr/bin/env python3
"""Bounded full-output height-four row search on the certified selected eight-plane."""

import hashlib
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

from p06_grade12_h5_post_h13_target_independent_audit import (
    UNIT_OPTIONS, local_options, read_payload, transform,
)
from p06_grade14_h4_three_source_independent_audit import right_charge, word_action
import p06_grade24_h3_f1_probe as fock

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
SOURCES = P06 / "actual-image-curvature-fourform-grade10-h4-eleven-source-inventory.json"
TARGET = P06 / "actual-image-curvature-fourform-grade10-h4-eleven-source-dual-target-preflight.json"
SELECTED11 = P06 / "actual-image-curvature-fourform-grade10-h14-two-row-necessary-binder-v1.json"
FINAL = P06 / "actual-image-curvature-fourform-grade10-selected11-all-image-factors-final-binder-v1.json"
OUT = P06 / "actual-image-curvature-fourform-grade10-selected8-h4-input0-fulloutput-v1.json"
SOURCE_INDICES = list(range(10, 16)) + list(range(26, 30)) + [34]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rref_witness(rows, width):
    basis, pivots, witnesses = [], [], []
    for label, original in rows:
        row = [Fraction(x) for x in original]
        for pivot, prior in zip(pivots, basis):
            if row[pivot]:
                factor = row[pivot]
                row = [row[k] - factor * prior[k] for k in range(width)]
        pivot = next((k for k, value in enumerate(row) if value), None)
        if pivot is None:
            continue
        divisor = row[pivot]
        row = [value / divisor for value in row]
        pivots.append(pivot)
        basis.append(row)
        witnesses.append((label, original))
        if len(basis) == width:
            break
    return witnesses


def main():
    assert not OUT.exists()
    source = json.loads(SOURCES.read_text())
    target = json.loads(TARGET.read_text())
    selected11 = json.loads(SELECTED11.read_text())
    final = json.loads(FINAL.read_text())
    assert all(x["passed"] for x in (source, target, selected11, final))
    assert len(source["entries"]) == len(SOURCE_INDICES) == 11
    assert [e["name"] for e in source["entries"]] == target["source_names"]
    states, starts, sizes, offsets, matrix = fock.load_pbw()
    inverse = {int(state): index for index, state in enumerate(states)}
    options = local_options(UNIT_OPTIONS)
    right = right_charge(0)
    assert right == {32768: -1}
    channel_maps = []
    channel_reports = []
    for source_index, entry in zip(SOURCE_INDICES, source["entries"]):
        path = ROOT / entry["split_payload"]
        assert sha(path) == entry["split_payload_sha256"]
        magic = {18: b"P06H10J1", 22: b"P06H14J1", 26: b"P06H18J1"}[entry["theta_degree"]]
        split = read_payload(path, magic)
        unit, rotor_stats = transform(split, options)
        after_t = defaultdict(int)
        hit_count = 0
        for mask, coefficient in unit.items():
            value, intermediate = word_action(mask, 32768)
            if value:
                after_t[intermediate] -= coefficient * value
                hit_count += 1
        output_numerator = defaultdict(int)
        for intermediate, coefficient in after_t.items():
            if not coefficient:
                continue
            index = inverse[intermediate]
            for k in range(sizes[index]):
                j = starts[index] + k
                raw = matrix[offsets[index] + k]
                assert raw % 256 == 0
                factor = raw // 256 + (660 if j == index else 0)
                if factor:
                    output_numerator[int(states[j])] += coefficient * factor
        scale = 1 << (entry["formal_degree"] // 2)
        assert all(value % scale == 0 for value in output_numerator.values())
        output = {state: value // scale for state, value in output_numerator.items() if value}
        channel_maps.append(output)
        channel_reports.append({
            "name": entry["name"], "full38_source_index": source_index,
            "split_sha256": sha(path), "split_terms": len(split),
            "unit_terms": len(unit), "rotor_pair_groups": rotor_stats["pair_groups"],
            "right_q_clifford_hits": hit_count, "after_t_nonzero": sum(bool(x) for x in after_t.values()),
            "full_output_nonzero": len(output),
        })
        print(entry["name"], len(split), len(unit), len(output), flush=True)
    all_outputs = sorted(set().union(*(mapping.keys() for mapping in channel_maps)))
    branches = {}
    for sign in ("plus", "minus"):
        eight = [[Fraction(x) for x in row] for row in final["branches"][sign]["source_kernel_basis"]]
        eleven = [[Fraction(x) for x in row] for row in selected11["branches"][sign]["remaining_full38_source_basis"]]
        full = [[sum(eight[r][k] * eleven[k][j] for k in range(11)) for j in range(38)]
                for r in range(8)]
        projected = []
        for output in all_outputs:
            row = [sum(full[r][index] * mapping.get(output, 0)
                       for index, mapping in zip(SOURCE_INDICES, channel_maps))
                   for r in range(8)]
            if any(row):
                projected.append((output, row))
        witness = rref_witness(projected, 8)
        branches[sign] = {
            "input_state": 0,
            "full_output_support_after_projection": len(projected),
            "raw_target_rank_on_selected8_for_input0": len(witness),
            "independent_witness_rows": [
                {"output_state": output, "selected8_row": [str(x) for x in row]}
                for output, row in witness
            ],
            "all_projected_rows": [
                {"output_state": output, "selected8_row": [str(x) for x in row]}
                for output, row in projected
            ],
        }
        print(sign, "rank", len(witness), "witness outputs", [x[0] for x in witness], flush=True)
    report = {
        "schema": "p06-grade10-selected8-h4-input0-fulloutput-v1",
        "passed": True,
        "source_channels": channel_reports,
        "branches": branches,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (SOURCES, TARGET, SELECTED11, FINAL, UNIT_OPTIONS, fock.PBW)},
        "scope": "All-output-charge raw h4 target on Fock input0, exact all11 actual first-h4 source channels projected to selected8. Ambient h3=N3+sN1 correction and all other input states remain open; no selector reduction follows from raw rank alone.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
