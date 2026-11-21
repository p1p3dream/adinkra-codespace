#!/usr/bin/env python3
"""Selected h10 q1 d20 target rows by pair-factorized exact dual contraction."""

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
Q1_SOURCE = BASE / "actual-image-curvature-fourform-grade10-q1-theta12-00100-source-independent-audit-v1.json"
Q3 = BASE / "actual-image-curvature-fourform-grade10-h10-q3-four-source-dual-v1.json"
H = BASE / "actual-image-curvature-fourform-grade14-q2-h6-inverse-rotor-options.bin"
S = BASE / "actual-image-curvature-fourform-grade14-h6-forward-options.bin"
PAIR = ROOT / "results/p06_pair_filtered_dual_contract_v1"
FORMAL = BASE / "actual-image-curvature-fourform-grade10-h10-q1-common-formal-v1.bin"
OUT = BASE / "actual-image-curvature-fourform-grade10-h10-q1-pair-dual-v1.json"
ROWS = ((2452, 1641), (27031, 5739))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def contract(formal, unit, degree):
    result = subprocess.run([str(PAIR), str(formal), str(unit), str(H), str(S), str(degree)],
                            text=True, capture_output=True, check=True)
    fields = dict(part.split("=", 1) for part in result.stdout.strip().split())
    return int(fields["numerator"]), fields


def main():
    manifest, q1_source, q3 = [json.loads(p.read_text()) for p in (MANIFEST, Q1_SOURCE, Q3)]
    assert manifest["passed"] and q1_source["passed"] and q3["passed"]
    entry = manifest["ordered_columns"][0]
    assert entry["name"] == "q1-theta12-00100-s0-copy1"
    payload = ROOT / entry["payload"]
    assert sha(payload) == entry["payload_sha256"]
    gpu = read(payload, b"P06PSGH1")
    positive = reconstruct(gpu, 12, -1)
    for root in (2, 1, 0):
        positive = source_step(positive, root, False)
    formal = formal_from_theta(positive, 12)
    assert len(formal) == 4004 and all(mask.bit_count() == 20 for mask in formal)
    write(FORMAL, b"P06F14I1", formal)
    states, starts, sizes, offsets, matrix = fock.load_pbw()
    wanted = {out for _, out in ROWS}
    reverse = {out: [] for out in wanted}
    for index, state in enumerate(states):
        for j in range(sizes[index]):
            target_index = starts[index] + j
            target = states[target_index]
            if target not in wanted:
                continue
            raw = matrix[offsets[index] + j]
            assert raw % 256 == 0
            factor = raw // 256 + (660 if target_index == index else 0)
            if factor:
                reverse[target].append((state, factor))
    paths = [MANIFEST, Q1_SOURCE, Q3, H, S, PAIR, payload, FORMAL, fock.PBW]
    # Validate the pair contractor against a separate two-stage d16 exterior
    # dual evaluation before using it for d20.
    q3_formal = BASE / "actual-image-curvature-fourform-grade10-h10-q3-index4-common-formal-v1.bin"
    q3_unit = BASE / "actual-image-curvature-fourform-grade10-h10-q3-dual-2452-1641-unit-v1.bin"
    q3_numerator, _ = contract(q3_formal, q3_unit, 8)
    assert q3_numerator == 14922547200 * 512
    paths.extend((q3_formal, q3_unit))
    rows = []
    for inp, out in ROWS:
        functional = defaultdict(int)
        for state, right_factor in right_q.right_charge_input(inp).items():
            for intermediate, fhat_factor in reverse[out]:
                for mask in allowed_masks(state, intermediate, 20):
                    value = fock.source_action(state, fock.terms([(mask, 1)])).get(intermediate, 0)
                    if value:
                        functional[mask] += right_factor * fhat_factor * value
        functional = {mask: value for mask, value in functional.items() if value}
        unit_path = BASE / f"actual-image-curvature-fourform-grade10-h10-q1-dual-{inp}-{out}-unit-v1.bin"
        write(unit_path, b"P06F14I1", functional)
        numerator, detail = contract(FORMAL, unit_path, 10)
        assert numerator % 2048 == 0
        rows.append({"input": inp, "output": out, "unit_dual_support": len(functional),
                     "numerator": str(numerator), "source_value": str(numerator // 2048),
                     "matching_pairs": int(detail["matching_pairs"]),
                     "nonzero_pairs": int(detail["nonzero_pairs"])})
        paths.append(unit_path)
    assert [int(row["source_value"]) for row in rows] == [14868480, -2706063360]
    receipt = {
        "schema": "p06-grade10-h10-q1-d20-pair-dual-v1",
        "passed": True,
        "source_formal_support": len(formal),
        "q3_independent_method_crosscheck_numerator": str(q3_numerator),
        "rows": rows,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in paths},
        "scope": "Exact selected raw h10 target rows for primitive q1 theta12, using local pair-polynomial coefficient at radical N10 and full archived PBW/right-Q dual. The pair contractor matches an independent two-stage d16 q3 target. Full h10 active-source matrix and selector reduction require separate binding.",
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
