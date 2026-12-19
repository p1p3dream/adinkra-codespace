#!/usr/bin/env python3
"""Independent exact h9 row2452 target and h8 correction binder."""
from __future__ import annotations

import hashlib
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_grade12_h5_post_h13_target_independent_audit import local_options, transform
from p06_grade12_h15_h17_pair_rotor_independent_audit import P06, ROOT, source
from p06_grade12_h15_source_jet_independent_audit import FULL, kernel, read, row


FIRST = P06 / "actual-image-curvature-fourform-grade12-h9-first-formal-sources.json"
LATER = P06 / "actual-image-curvature-fourform-grade12-h9-later-formal-sources.json"
SOURCE_OPTIONS = P06 / "actual-image-curvature-fourform-grade12-h7-source-inverse-options.bin"
UNIT_OPTIONS = P06 / "actual-image-curvature-fourform-grade12-h7-inverse-dual-options.bin"
PRIMARY_ROW = P06 / "actual-image-curvature-fourform-grade12-h9-post-h5-row2452-dual-target.json"
PRIMARY_BINDER = P06 / "actual-image-curvature-fourform-grade12-h9-post-h5-necessary-reduction.json"
OUT = P06 / "actual-image-curvature-fourform-grade12-h9-post-h5-necessary-reduction-independent-audit.json"
CORRECTIONS = (
    ("N8", "actual-image-curvature-fourform-grade12-h11-lower-n8-row2452-independent-audit.json", 532214),
    ("N6", "actual-image-curvature-fourform-grade12-h11-lower-n6-row2452-independent-audit.json", 335372),
    ("N4", "actual-image-curvature-fourform-grade12-h11-lower-n4-row2452-independent-audit.json", 78436),
    ("N2", "actual-image-curvature-fourform-grade12-h11-lower-n2-row2452-independent-audit.json", 5138),
)
N0 = P06 / "actual-image-curvature-fourform-grade12-h11-lower-n0-four-rows-independent-audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def fhat_row() -> dict[int, int]:
    states, starts, sizes, offsets, matrix = fock.load_pbw()
    result = defaultdict(int)
    for i, middle in enumerate(states):
        for j in range(sizes[i]):
            output_index = starts[i]+j
            if states[output_index] != 1641:
                continue
            raw = matrix[offsets[i]+j]
            assert raw % 256 == 0
            factor = raw//256+(660 if i == output_index else 0)
            result[middle] += factor
    return {state: value for state, value in result.items() if value}


def selected_source_target(unit: dict[int, int], reverse: dict[int, int]) -> tuple[int, int]:
    prepared = fock.terms(unit.items())
    direct_checks = fock.verify_paired_antisymmetry(
        list(unit.items())[:32], prepared[:32], right_q.right_charge_input(2452).keys())
    assert direct_checks > 0
    total = hits = 0
    for state, right in right_q.right_charge_input(2452).items():
        output = fock.source_action(state, prepared)
        for middle, coefficient in output.items():
            if middle in reverse:
                total += right*coefficient*reverse[middle]
                hits += 1
    return total, hits


def residual_basis_four():
    full = json.loads(FULL.read_text())
    names = full["ordered_columns"]
    h3 = read("h3-six-source-dual-target-preflight")["rows"]
    h5 = read("h5-seven-source-dual-target-preflight")["rows"]
    h7 = read("h7-twelve-source-dual-target-preflight")["rows"]
    h9 = read("h9-fourteen-source-dual-target-preflight")["rows"]
    h11 = read("h11-twelve-source-dual-target-preflight")["rows"]
    h11more = read("h11-additional-source-dual-target-preflight")["rows"]
    h13 = read("h13-thirteen-source-dual-target-preflight")["rows"]
    h13more = read("h13-additional-source-dual-target-preflight")["rows"]
    selected = (h3[:4]+h5[:3]+h7[:2]+h9[:2]+
                [h11[1],h11more[0],h11more[2],h11more[3],
                 h13[2],h13more[0],h13more[1]])
    result = {}
    for branch in ("plus", "minus"):
        equations = [list(map(int, entry["row"])) for entry in full["branches"][branch]["C_witnesses"]]
        for i in (26, 27, 28):
            vector = [0]*29
            vector[i] = 1
            equations.append(vector)
        equations.extend(row(entry, names) for entry in selected)
        basis = kernel(equations, 29)
        assert len(basis) == 5
        result[branch] = (names, basis[:4])
    return result


def main() -> None:
    first, later, primary, binder = [json.loads(path.read_text()) for path in
                                     (FIRST, LATER, PRIMARY_ROW, PRIMARY_BINDER)]
    assert all(report["passed"] for report in (first, later, primary, binder))
    assert len(first["entries"]) == 7 and len(later["entries"]) == 7
    source_options, unit_options = local_options(SOURCE_OPTIONS), local_options(UNIT_OPTIONS)
    reverse = fhat_row()
    assert reverse == {1641: 660, 2454: -660}
    active_names = [entry["name"] for entry in first["entries"]]
    bases = residual_basis_four()
    for branch, (names, basis) in bases.items():
        assert all(all(vector[names.index(entry["name"])] == 0 for entry in later["entries"])
                   for vector in basis)
    raw_values = {}
    source_reports = []
    for entry in first["entries"]:
        name = entry["name"]
        path = ROOT / entry["formal_payload"]
        assert sha(path) == entry["formal_payload_sha256"]
        formal = source(path)
        radical = entry.get("first_radical_degree", entry.get("radical_degree"))
        split, split_stats = transform(formal, source_options, radical)
        unit, unit_stats = transform(split, unit_options)
        raw, hits = selected_source_target(unit, reverse)
        scale = 2*(1 << (entry["formal_degree"]//2))
        assert raw % scale == 0
        value = raw//scale
        assert value == primary["rows"][0]["source_values"][name]
        raw_values[name] = value
        source_reports.append({"name": name, "formal_support": len(formal),
                               "split_support": len(split), "unit_support": len(unit),
                               "normalization": scale, "raw_target": raw,
                               "normalized_row": value, "right_Q_Fhat_hits": hits})
        print(name, value, len(split), len(unit), flush=True)
    projected = {}
    for branch, (names, basis) in bases.items():
        result = [sum(vector[names.index(name)]*raw_values[name] for name in active_names)
                  for vector in basis]
        assert result == list(map(int, binder["branches"][branch]["selected_h9_target_row_on_source_basis"]))
        assert result[0] == result[2] == 0 and (result[1] or result[3])
        projected[branch] = result
    checks = []
    for name, filename, count in CORRECTIONS:
        path = P06 / filename
        report = json.loads(path.read_text())
        assert report["passed"]
        assert sum(item["raw_target_weight_columns"] for item in report["entries"]) == count
        assert all(item["all_rows_zero"] and item["unit_input_output"] == [2452, 1641]
                   for item in report["entries"])
        checks.append({"correction": name, "raw_weight_columns": count, "audit_sha256": sha(path)})
    n0 = json.loads(N0.read_text())
    assert n0["passed"]
    row0 = next(item for item in n0["rows"] if item["unit_input_output"] == [2452, 1641])
    assert len(row0["sectors"]) == 2 and all(item["selected_Fhat_row"] == [0, 0]
                                                for item in row0["sectors"])
    receipt = {
        "schema": "p06-grade12-h9-post-h5-necessary-reduction-independent-audit-v1",
        "passed": True,
        "literal_unit_row": [2452, 1641],
        "fhat_reverse_row": [[1641, 660], [2454, -660]],
        "active_source_reports": source_reports,
        "post_h5_h9_target_row": {key: list(map(str, value)) for key, value in projected.items()},
        "complete_ambient_h8_correction_row_zero": True,
        "correction_audits": checks,
        "N0_highest_lines": 2,
        "necessary_source_dimension": {"before": 4, "after": 3},
        "scope": "Independent direct source-to-split-to-unit h9 selected-row replay for all seven post-h5-active source channels, plus complete ambient h8 same-row correction audits N8+sN6+s²N4+s³N2+s⁴N0. This proves a necessary 4-to-3 source reduction only. All-input h9 rank, later heights and full selector remain separate.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (FIRST, LATER, PRIMARY_ROW, PRIMARY_BINDER, SOURCE_OPTIONS,
                          UNIT_OPTIONS, FULL, fock.PBW, N0,
                          *(P06 / filename for _, filename, _ in CORRECTIONS))},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
