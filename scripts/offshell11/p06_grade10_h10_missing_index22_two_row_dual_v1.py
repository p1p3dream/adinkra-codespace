#!/usr/bin/env python3
"""Exact h10 higher-jet rows for previously omitted dressed source 22."""

import hashlib
import json
import subprocess
from collections import defaultdict
from pathlib import Path

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_grade14_h8_q1_dual_target_probe import allowed_masks, read, write


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
FORMAL = BASE / "actual-image-curvature-fourform-grade14-q3-20100-copy1-common-formal.bin"
JETS = BASE / "actual-image-curvature-fourform-grade14-q3-h4-filtered-jets.json"
INVERSE = BASE / "actual-image-curvature-fourform-grade14-q3-h4-filtered-rotor-options.bin"
FORWARD = BASE / "actual-image-curvature-fourform-grade14-h10-dual-options.bin"
EXE = ROOT / "results/p06_grade14_filtered_rotor_generic"
SPLIT_NUM = BASE / "actual-image-curvature-fourform-grade10-h10-index22-n6-split-numerator-v1.bin"
OUT = BASE / "actual-image-curvature-fourform-grade10-h10-missing-index22-two-row-dual-v1.json"
ROWS = ((2452, 1641), (27031, 5739))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    jets = json.loads(JETS.read_text())
    assert jets["passed"]
    entry = next(item for item in jets["entries"] if item["copy"] == 1)
    assert sha(FORMAL) == entry["formal_sha256"]
    assert sha(INVERSE) == jets["options_sha256"]
    formal = read(FORMAL, b"P06F14I1")
    assert len(formal) == entry["formal_terms"] and all(mask.bit_count() == 12 for mask in formal)
    run = subprocess.run([str(EXE), str(FORMAL), str(INVERSE), str(SPLIT_NUM), "6"],
                         check=True, text=True, capture_output=True)
    numerator = read(SPLIT_NUM, b"P06F14O1")
    assert numerator and all(value % 2 == 0 for value in numerator.values())
    split = {mask: value // 2 for mask, value in numerator.items() if value}
    assert all((mask & 65535).bit_count() == 6 for mask in split)
    states, starts, sizes, offsets, matrix = fock.load_pbw()
    reverse = {}
    wanted = {out for _, out in ROWS}
    for out in wanted:
        reverse[out] = []
    for index, state in enumerate(states):
        for j in range(sizes[index]):
            target_index = starts[index] + j
            out = states[target_index]
            if out not in wanted:
                continue
            raw = matrix[offsets[index] + j]
            assert raw % 256 == 0
            factor = raw // 256 + (660 if index == target_index else 0)
            if factor:
                reverse[out].append((state, factor))
    paths = [FORMAL, JETS, INVERSE, FORWARD, EXE, SPLIT_NUM, fock.PBW]
    rows = []
    for inp, out in ROWS:
        functional = defaultdict(int)
        for state, right_factor in right_q.right_charge_input(inp).items():
            for intermediate, fhat_factor in reverse[out]:
                for mask in allowed_masks(state, intermediate, 12):
                    value = fock.source_action(state, fock.terms([(mask, 1)])).get(intermediate, 0)
                    if value:
                        functional[mask] += right_factor * fhat_factor * value
        functional = {mask: value for mask, value in functional.items() if value}
        unit_path = BASE / f"actual-image-curvature-fourform-grade10-h10-index22-{inp}-{out}-unit-dual-v1.bin"
        split_path = BASE / f"actual-image-curvature-fourform-grade10-h10-index22-{inp}-{out}-split-dual-v1.bin"
        write(unit_path, b"P06F14I1", functional)
        dual_run = subprocess.run([str(EXE), str(unit_path), str(FORWARD), str(split_path), "6"],
                                  check=True, text=True, capture_output=True)
        dual = read(split_path, b"P06F14O1")
        numerator_value = sum(value * dual.get(mask, 0) for mask, value in split.items())
        assert numerator_value % 64 == 0
        value = numerator_value // 64
        rows.append({"input": inp, "output": out, "source_index": 22,
                     "raw_target_value": value, "unit_dual_support": len(functional),
                     "split_dual_support": len(dual), "pbw_reverse_support": len(reverse[out]),
                     "dual_run": dual_run.stdout.strip()})
        paths.extend((unit_path, split_path))
    receipt = {
        "schema": "p06-grade10-h10-missing-index22-two-row-dual-v1",
        "passed": True,
        "source_index": 22,
        "source_name": "q5-theta20-20100-s1-copy1",
        "formal_degree": 12,
        "split_radical_degree": 6,
        "common_parameter_scale": "1/2",
        "forward_unit_scale": "1/64",
        "split_support": len(split),
        "source_split_run": run.stdout.strip(),
        "rows": rows,
        "scope": "Corrects a source-coverage omission in old h10 two-row binder: actual higher h10 jet of index22 on both literal rows, via formal-to-N6 split inverse rotor, common A-prime /2, unit-dual forward rotor, full PBW/right-Q and /64 unit normalization. Index32 and corrected source-basis projection are separate.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in paths},
    }
    OUT.write_text(json.dumps(receipt, sort_keys=True, separators=(",", ":")) + "\n")
    print(OUT, sha(OUT), [(r["input"], r["output"], r["raw_target_value"]) for r in rows])


if __name__ == "__main__":
    main()
