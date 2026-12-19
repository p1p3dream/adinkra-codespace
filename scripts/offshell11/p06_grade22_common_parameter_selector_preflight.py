#!/usr/bin/env python3
"""Exact grade22 common-parameter source jets and first right-Q target."""
from __future__ import annotations

import hashlib
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as base
import p06_grade24_h3_right_q_type768_probe as gate
from p06_curvature_fourform_grade24_selector_weight_preflight import combine, form_source, sign, wedge_l
from p06_grade20_q1_h3_selector_span import unit_source


ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
OUT = P06 / "actual-image-curvature-fourform-grade22-common-parameter-selector-preflight.json"
RELATION = P06 / "actual-image-curvature-fourform-grade22-regular-relation-inventory.json"
JOIN = P06 / "actual-image-curvature-fourform-grade22-q1-four-column-join.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def right_ftr(source: dict[int, int], state: int, pbw, inverse: dict[int, int]):
    records = sorted(source.items())
    prepared = base.terms(records)
    radical = gate.right_charge_input(state)
    checks = base.verify_paired_antisymmetry(records, prepared, radical.keys())
    after = defaultdict(int)
    for input_state, factor in radical.items():
        for target, value in base.source_action(input_state, prepared).items():
            after[target] += factor * value
    after = {key: value for key, value in after.items() if value}
    output, rows = gate.left_f_after_t(after, pbw, inverse)
    return after, output, checks, rows


def main() -> None:
    relation = json.loads(RELATION.read_text())
    join = json.loads(JOIN.read_text())
    assert relation["passed"] and relation["relation_descending_dimension"] == 4
    assert join["passed"] and all(branch["primitive_integer_kernel"] == [10, -24, -154, 3]
                                  for branch in join["branches"].values())
    raw = base.GAMMA.read_bytes()
    gamma = np.frombuffer(raw, dtype="<i2", count=11 * 32 * 32,
                          offset=72).astype(np.int64).reshape(11, 32, 32)
    charge = np.zeros((32, 32), dtype=np.int64)
    for a in range(32):
        charge[a, 31 - a] = sign(a)
    zv = form_source(gamma, charge, (6, 7, 8, 9), 16)
    zw = form_source(gamma, charge, (1, 7, 8, 9), 16)
    zb = form_source(gamma, charge, (7, 8, 9), 8)
    assert zv == {(1 << 30) | (1 << 31): -16}
    assert zw == {(1 << 14) | (1 << 15): -16}
    l2v = wedge_l(wedge_l(zv, 1), 2)
    l2w = wedge_l(wedge_l(zw, 1), 2)
    lb = wedge_l(zb, 1)
    l3b = wedge_l(wedge_l(wedge_l(zb, 1), 2), 3)
    # Twice the source on A'=w1 wedge B avoids a common denominator two.
    # P_G A'=(v1+s w1) wedge B/2, i_p A'=B/2.
    jets = [combine((10, l2v), (3, l3b)),
            combine((10, l2w), (-24, lb), (-154, zv)),
            combine((-154, zw))]
    assert [len(jet) for jet in jets] == [819, 120, 1]
    blocks: dict[int, dict[int, int]] = {}
    components: dict[int, list[dict]] = {}
    for j, jet in enumerate(jets):
        by_n: dict[int, dict[int, int]] = {}
        for mask, value in jet.items():
            n = (mask & 65535).bit_count()
            by_n.setdefault(n, {})[mask] = value
        for n, group in by_n.items():
            h = 2 * j + n
            blocks[h] = combine((1, blocks.get(h, {})), (1, group))
            components.setdefault(h, []).append({"s_order": j, "radical_degree": n,
                                                   "terms": len(group)})
    assert {h: len(blocks[h]) for h in blocks} == {2: 92, 4: 756, 6: 92}
    assert all(h % 2 == 0 for h in blocks)
    rotor = np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1] + gamma[6])
    unit_h2 = unit_source(blocks[2], rotor)
    assert len(unit_h2) == 368
    pbw = base.load_pbw()
    inverse = {state: index for index, state in enumerate(pbw[0])}
    after1, out1, checks1, rows1 = right_ftr(unit_h2, 54817, pbw, inverse)
    after2, out2, checks2, rows2 = right_ftr(unit_h2, 5864, pbw, inverse)
    assert out1 == {26898: 93265920, 38433: -93265920}
    assert out2 == {27070: -41902080, 38635: 41902080}
    assert rows1 and rows2
    mutated = combine((11, l2v), (-154, zv))
    mutated_unit = unit_source(mutated, rotor)
    _, mutated_out, _, _ = right_ftr(mutated_unit, 54817, pbw, inverse)
    delta = mutated_out.get(26898, 0) - out1[26898]
    assert delta
    receipt = {
        "schema": "p06-grade22-fourform-common-parameter-selector-preflight-v1",
        "passed": True,
        "source_relation": "A'=w1 wedge B, i_p A'=B/2, P_G A'=p wedge B/2, p=v1+s w1, p²=s",
        "constrained_kernel_column_order": ["q0 theta26 P_G", "q1 theta28 i_p P_G",
                                             "q2 theta30 p² P_G", "q1 theta24 i_p"],
        "constrained_kernel": [10, -24, -154, 3],
        "source_scale": "2*T(A')",
        "source_jets": ["10 (L²/2) Z4(v1 wedge B)+3 (L³/3!) Z3(B)",
                        "10 (L²/2) Z4(w1 wedge B)-24 L Z3(B)-154 Z4(v1 wedge B)",
                        "-154 Z4(w1 wedge B)"],
        "source_jet_supports": [len(jet) for jet in jets],
        "h_block_supports": {str(h): len(blocks[h]) for h in sorted(blocks)},
        "h_components": {str(h): components[h] for h in sorted(components)},
        "h2_unit_source_terms": len(unit_h2),
        "h2_F_T_right_r": {"54817": sorted(out1.items()), "5864": sorted(out2.items())},
        "h2_after_T_support": [len(after1), len(after2)],
        "h2_direct_term_checks": [checks1, checks2],
        "h2_projector_rows": [rows1, rows2],
        "h2_source_mutation_first_target_delta": delta,
        "correction_gap": "A nonzero h2 type768 right-Q target is not yet a selector obstruction. The h1 correction source has one possible Spin9 type768 channel from physical84 tensor radical16; its C_sigma membership and F image must be checked.",
        "scope": "Complete grade22 constrained source line on one common physical-null 84 highest parameter and exact first right-Q target. Intrinsic selector membership remains open pending the h1 constrained correction solve.",
        "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in
                         (RELATION, JOIN, base.GAMMA, base.PBW)},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), delta)


if __name__ == "__main__":
    main()
