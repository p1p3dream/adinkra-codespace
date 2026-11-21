#!/usr/bin/env python3
"""Independent h13 selected target and post-h11 projection."""
from __future__ import annotations

import hashlib
import json
import os
import subprocess
from collections import defaultdict
from pathlib import Path

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_grade12_h9_q1_target_independent_audit import masks, read, write
from p06_grade12_h5_necessary_independent_audit import nullspace
from p06_grade12_h7_necessary_independent_audit import image_matrix, lift_vectors

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
MANIFEST = P06 / "actual-image-curvature-fourform-grade12-h13-thirteen-formal-source-manifest.json"
ROW_INPUT = int(os.environ.get("P06_H13_ROW_INPUT", "2452"))
assert ROW_INPUT in (2452, 46241, 6169)
PRIMARY = P06 / ("actual-image-curvature-fourform-grade12-h13-"
                 + ("thirteen-source-dual-target-preflight.json" if ROW_INPUT == 2452
                    else "additional-source-dual-target-preflight.json"))
FULL = P06 / "actual-image-curvature-fourform-grade12-full29-stream-rank.json"
FORWARD = P06 / "actual-image-curvature-fourform-grade12-h7-forward-dual-options.bin"
INVERSE = P06 / "actual-image-curvature-fourform-grade12-h7-inverse-dual-options.bin"
EXE = ROOT / "results/p06_grade12_h9_block_rotor_independent"
OUT = P06 / f"actual-image-curvature-fourform-grade12-h13-row{ROW_INPUT}-independent-audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    manifest = json.loads(MANIFEST.read_text())
    primary = json.loads(PRIMARY.read_text())
    full = json.loads(FULL.read_text())
    assert manifest["passed"] and primary["passed"] and full["passed"]
    assert len(manifest["entries"]) == 13
    grouped = defaultdict(list)
    for entry in manifest["entries"]:
        path = ROOT / entry["formal_payload"]
        assert sha(path) == entry["formal_payload_sha256"]
        formal = read(path, b"P06F14I1")
        assert len(formal) == entry["formal_support"]
        grouped[(entry["formal_degree"], entry["radical_degree"])].append((entry["name"], formal))
        assert entry["height"] == 13
        assert entry["radical_degree"] + 2 * entry["s_order"] == 13
    assert set(grouped) == {(18, 11), (14, 9), (10, 7), (6, 5)}
    inp, out = {2452: (2452, 1641), 46241: (46241, 45673),
                6169: (6169, 5739)}[ROW_INPUT]
    row = next(x for x in primary["rows"] if (x["input"], x["output"]) == (inp, out))
    states, starts, sizes, offsets, matrix = fock.load_pbw()
    reverse = []
    for i, state in enumerate(states):
        for j in range(sizes[i]):
            dest = starts[i] + j
            if states[dest] != out:
                continue
            raw = matrix[offsets[i] + j]
            assert raw % 256 == 0
            value = raw // 256 + (660 if dest == i else 0)
            if value:
                reverse.append((state, value))
    assert sorted(reverse) == [tuple(x) for x in row["fhat_reverse_row"]]
    values = {}
    support = {}
    for degree, radical in sorted(grouped, reverse=True):
        functional = defaultdict(int)
        for state, right in right_q.right_charge_input(inp).items():
            for middle, left in reverse:
                for word in masks(state, middle, degree):
                    action = fock.source_action(state, fock.terms([(word, 1)])).get(middle, 0)
                    if action:
                        functional[word] += right * left * action
        functional = {key: value for key, value in functional.items() if value}
        prefix = ROOT / f"results/p06_grade12_h13_independent_{inp}_d{degree}"
        source_path = Path(str(prefix) + "_input.bin")
        stage1 = Path(str(prefix) + "_n.bin")
        stage2_input = Path(str(prefix) + "_second_input.bin")
        stage2 = Path(str(prefix) + "_formal.bin")
        write(source_path, functional)
        subprocess.run([str(EXE), str(source_path), str(FORWARD), str(stage1), str(radical)],
                       check=True, capture_output=True)
        first = read(stage1, b"P06F14O1")
        write(stage2_input, first)
        subprocess.run([str(EXE), str(stage2_input), str(INVERSE), str(stage2), "-1"],
                       check=True, capture_output=True)
        dual = read(stage2, b"P06F14O1")
        for name, formal in grouped[(degree, radical)]:
            numerator = sum(value * dual.get(mask, 0) for mask, value in formal.items())
            denominator = 2 * (1 << (degree // 2))
            assert numerator % denominator == 0
            values[name] = numerator // denominator
        support[f"d{degree}n{radical}"] = [len(functional), len(first), len(dual)]
        print(degree, radical, support[f"d{degree}n{radical}"], flush=True)
    assert values == row["source_values"]
    names = full["ordered_columns"]
    paths = {
        "h3": "actual-image-curvature-fourform-grade12-h3-hook-target-independent-audit.json",
        "h5": "actual-image-curvature-fourform-grade12-h5-target-independent-audit.json",
        "h7": "actual-image-curvature-fourform-grade12-h7-target-independent-audit.json",
        "h9": "actual-image-curvature-fourform-grade12-h9-fourteen-target-independent-audit.json",
        "h11_first": "actual-image-curvature-fourform-grade12-h11-twelve-target-independent-audit.json",
        "h11_other": "actual-image-curvature-fourform-grade12-h11-additional-target-independent-audit.json",
    }
    prev = {key: json.loads((P06 / name).read_text()) for key, name in paths.items()}
    assert all(x["passed"] for x in prev.values())
    branches = {}
    for branch in ("plus", "minus"):
        kernel = full["branches"][branch]["C_integer_kernel_basis"]
        h1 = [v for v in kernel if v[-3:] == [0, 0, 0]]
        h3 = lift_vectors(h1, nullspace(image_matrix(prev["h3"]["rows"], names, h1)))
        h5 = lift_vectors(h3, nullspace(image_matrix(prev["h5"]["rows"], names, h3)))
        h7 = lift_vectors(h5, nullspace(image_matrix(prev["h7"]["rows"][:2], names, h5)))
        h9 = lift_vectors(h7, nullspace(image_matrix(prev["h9"]["rows"], names, h7)))
        assert len(h9) == 12
        first = prev["h11_first"]["rows"]
        other = prev["h11_other"]["rows"]
        h11_rows = [next(x for x in first if (x["input"], x["output"]) == (27031, 5739))]
        h11_rows += [next(x for x in other if (x["input"], x["output"]) == pair)
                     for pair in ((2452, 1641), (46241, 45673), (6169, 5739))]
        h11 = lift_vectors(h9, nullspace(image_matrix(h11_rows, names, h9)))
        assert len(h11) == 8
        projected = image_matrix([{"input": inp, "output": out, "source_values": values}], names, h11)[0]
        branches[branch] = {
            "post_h11_dimension": 8,
            "selected_h13_row_rank": int(any(projected)),
            "first_nonzero": str(next((x for x in projected if x), 0)),
            "projected_row": [str(x) for x in projected],
        }
    report = {
        "schema": f"p06-grade12-h13-row{ROW_INPUT}-independent-audit-v1",
        "passed": True,
        "primary_sha256": sha(PRIMARY),
        "source_values": values,
        "functional_dual_supports": support,
        "branches": branches,
        "independent_rotor_cpp_sha256": sha(ROOT / "scripts/offshell11/p06_grade12_h9_block_rotor_independent.cpp"),
        "scope": f"Independent exact raw h13 selected target row{ROW_INPUT} and post-h11 four-row 8D projection. N12 and lower h12 correction sectors remain separate; no selector reduction claimed.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
