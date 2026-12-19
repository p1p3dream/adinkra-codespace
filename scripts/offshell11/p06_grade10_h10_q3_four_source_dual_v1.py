#!/usr/bin/env python3
"""Exact selected h10 target rows for the four primitive q3 sources."""

import hashlib
import json
import subprocess
from collections import defaultdict
from pathlib import Path

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_grade14_h8_q1_dual_target_probe import allowed_masks, read, write
from p06_grade16_aux_hook_independent_audit import reconstruct
from p06_grade18_hook_common_parameter_jets import formal_from_theta
from p06_psi_gamma_traceless_highest import source_step


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
MANIFEST = BASE / "actual-image-curvature-fourform-grade10-full38-source-manifest.json"
SOURCE = BASE / "actual-image-curvature-fourform-grade10-q3-theta16-primitive-sources.json"
FORWARD = BASE / "actual-image-curvature-fourform-grade14-h10-dual-options.bin"
INVERSE = BASE / "actual-image-curvature-fourform-grade12-h7-inverse-dual-options.bin"
EXE = ROOT / "results/p06_grade14_filtered_rotor_generic"
OUT = BASE / "actual-image-curvature-fourform-grade10-h10-q3-four-source-dual-v1.json"
ROWS = ((2452, 1641), (27031, 5739))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    manifest, source = json.loads(MANIFEST.read_text()), json.loads(SOURCE.read_text())
    assert manifest["passed"] and source["passed"]
    assert sha(FORWARD) == sha(BASE / "actual-image-curvature-fourform-grade12-h7-forward-dual-options.bin")
    expected = [4, 5, 6, 7]
    entries = []
    paths = [MANIFEST, SOURCE, FORWARD, INVERSE, EXE, fock.PBW]
    for index in expected:
        col = manifest["ordered_columns"][index]
        path = ROOT / col["payload"]
        assert sha(path) == col["payload_sha256"] and col["theta_degree"] == 16
        gpu = read(path, b"P06PSGH1")
        positive = reconstruct(gpu, 16, -1)
        for root in (2, 1, 0):
            positive = source_step(positive, root, False)
        formal = formal_from_theta(positive, 16)
        assert formal and all(mask.bit_count() == 16 for mask in formal)
        formal_path = BASE / f"actual-image-curvature-fourform-grade10-h10-q3-index{index}-common-formal-v1.bin"
        write(formal_path, b"P06F14I1", formal)
        entries.append((index, col["name"], formal, formal_path))
        paths.extend((path, formal_path))
        print("formal", index, len(formal), flush=True)
    states, starts, sizes, offsets, matrix = fock.load_pbw()
    wanted = {out for _, out in ROWS}
    reverse = {out: [] for out in wanted}
    for index, state in enumerate(states):
        for j in range(sizes[index]):
            out_index = starts[index] + j
            out = states[out_index]
            if out not in wanted:
                continue
            raw = matrix[offsets[index] + j]
            assert raw % 256 == 0
            factor = raw // 256 + (660 if out_index == index else 0)
            if factor:
                reverse[out].append((state, factor))
    rows = []
    for inp, out in ROWS:
        functional = defaultdict(int)
        for state, right_factor in right_q.right_charge_input(inp).items():
            for intermediate, fhat_factor in reverse[out]:
                for mask in allowed_masks(state, intermediate, 16):
                    value = fock.source_action(state, fock.terms([(mask, 1)])).get(intermediate, 0)
                    if value:
                        functional[mask] += right_factor * fhat_factor * value
        functional = {mask: value for mask, value in functional.items() if value}
        unit_path = BASE / f"actual-image-curvature-fourform-grade10-h10-q3-dual-{inp}-{out}-unit-v1.bin"
        split_path = BASE / f"actual-image-curvature-fourform-grade10-h10-q3-dual-{inp}-{out}-split-v1.bin"
        split_input = BASE / f"actual-image-curvature-fourform-grade10-h10-q3-dual-{inp}-{out}-split-input-v1.bin"
        formal_path = BASE / f"actual-image-curvature-fourform-grade10-h10-q3-dual-{inp}-{out}-formal-v1.bin"
        write(unit_path, b"P06F14I1", functional)
        first = subprocess.run([str(EXE), str(unit_path), str(FORWARD), str(split_path), "8"],
                               check=True, text=True, capture_output=True)
        split = read(split_path, b"P06F14O1")
        write(split_input, b"P06F14I1", split)
        second = subprocess.run([str(EXE), str(split_input), str(INVERSE), str(formal_path), "-1"],
                                check=True, text=True, capture_output=True)
        dual = read(formal_path, b"P06F14O1")
        values = {}
        for index, name, source_formal, _ in entries:
            numerator = sum(value * dual.get(mask, 0) for mask, value in source_formal.items())
            assert numerator % 512 == 0
            values[name] = numerator // 512
        rows.append({"input": inp, "output": out, "source_values": values,
                     "unit_dual_support": len(functional), "split_dual_support": len(split),
                     "formal_dual_support": len(dual), "first_run": first.stdout.strip(),
                     "second_run": second.stdout.strip()})
        paths.extend((unit_path, split_path, split_input, formal_path))
        print("row", inp, out, values, flush=True)
    receipt = {
        "schema": "p06-grade10-h10-q3-four-source-selected-dual-v1",
        "passed": True,
        "source_indices": expected,
        "rows": rows,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in paths},
        "scope": "Exact two selected raw h10 target rows for four primitive q3 theta16 channels. It uses full archived PBW/right-Q and two exterior dual transforms at N8. All-channel h10 selected kernel, h9 ambient correction, and selector conclusion are separate.",
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
