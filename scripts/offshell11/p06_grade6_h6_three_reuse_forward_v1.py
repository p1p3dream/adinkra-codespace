#!/usr/bin/env python3
"""Three non-vacuum, correction-clean h6 rows on the grade-six source."""

import json
from collections import defaultdict

import numpy as np

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_grade10_h12_full21_row0_2_dual_independent_v1 import formal_source, transform
from p06_grade12_h15_h17_pair_rotor_independent_audit import pair_data, selected_radical
from p06_grade14_h2_n1_weight_row_independent_audit import fhat_rows
from p06_grade6_h4_first_jets_v1 import ROOT, P06, MANIFEST, bound, read, sha

LOWER = P06 / "actual-image-curvature-fourform-grade10-h6-lower-n3-n1-independent-binder-v1.json"
N5 = [P06 / f"actual-image-curvature-fourform-grade10-h6-n5-{name}-full-independent-audit-v1.json"
      for name in ("first", "second", "third")]
OUT = P06 / "actual-image-curvature-fourform-grade6-h6-three-reuse-forward-v1.json"
INDICES = (5, 6, 7, 8, 9, 10, 28, 29, 30, 31, 32, 33, 44, 45, 46, 47, 52)


def main():
    assert not OUT.exists()
    paths = [MANIFEST, LOWER] + N5
    manifest, lower, *n5 = [json.loads(path.read_text()) for path in paths]
    assert all(item["passed"] for item in (manifest, lower, *n5))
    rows = [tuple(row) for row in lower["literal_rows"]]
    assert rows == [(54817,26898),(6169,5739),(46241,27058)]
    assert lower["N1_raw_weight_columns_per_row"] == 636
    assert lower["N3_raw_weight_columns_per_row"] == 24484
    assert lower["all_three_lower_rows_zero"]
    for row, receipt in zip(rows, n5):
        assert all(entry["all_rows_zero"] and entry["unit_input_output"] == list(row)
                   for entry in receipt["entries"])
        assert sum(entry["raw_target_weight_columns"] for entry in receipt["entries"]) == 186679
    gb = fock.GAMMA.read_bytes()
    assert gb[:8] == b"SQPGATE1"
    gamma = np.frombuffer(gb, dtype="<i2", count=11*32*32, offset=72).astype(np.int64).reshape(11,32,32)
    h = np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1] + gamma[6])
    local = [(int(h[i,i]), int(h[i,16+i]), int(h[16+i,i]), int(h[16+i,16+i]))
             for i in range(16)]
    reverse = fhat_rows({out for _, out in rows})
    right = {inp: right_q.right_charge_input(inp) for inp, _ in rows}
    signs = pair_data()
    bindings = {str(path.relative_to(ROOT)): sha(path)
                for path in (*paths, fock.GAMMA, fock.PBW)}
    records = []
    for index in INDICES:
        item = manifest["entries"][index]
        height, radical, s_order = bound(item)
        assert height == 6
        formal = formal_source(dict(item, theta_degree=item["theta"]))
        sampled, numerator = selected_radical(formal, radical, signs, True)
        assert numerator and sampled["nonzero"] == len(numerator)
        assert all(value % 2 == 0 for value in numerator.values())
        split = {mask: value // 2 for mask, value in numerator.items()}
        jet_path = P06 / f"actual-image-curvature-fourform-grade6-column{index:02d}-h6-n{radical}-jet-v1.bin"
        if jet_path.exists():
            assert read(jet_path, b"P06H06J1") == split
            bindings[str(jet_path.relative_to(ROOT))] = sha(jet_path)
        unit = transform(split, local)
        prepared = fock.terms(sorted(unit.items()))
        after_by_input = {}
        for inp, states in right.items():
            after = defaultdict(int)
            for state, factor in states.items():
                for output, value in fock.source_action(state, prepared).items():
                    after[output] += factor * value
            after_by_input[inp] = {state: value for state, value in after.items() if value}
        values = {f"{inp}:{out}": sum(after_by_input[inp].get(state,0) * factor
                                        for state, factor in reverse[out].items())
                  for inp, out in rows}
        records.append({"index": index, "radical_degree": radical,
                        "radial_s_order": s_order, "split_terms": len(split),
                        "unit_numerator_terms": len(unit),
                        "after_source_terms": {str(inp): len(value)
                                               for inp, value in after_by_input.items()},
                        "row_numerators": values})
        print(index, len(split), values, flush=True)
    report = {"schema": "p06-grade6-h6-three-reuse-forward-v1", "passed": True,
              "source_indices": list(INDICES), "literal_rows": [list(row) for row in rows],
              "complete_ambient_h5_correction": "N5+sN3+s^2N1",
              "complete_raw_target_weight_columns_zero_per_row": {"N1":636,"N3":24484,"N5":186679},
              "normalization": "Unscaled exact integer source numerators; column-specific nonzero powers of two do not affect rank on these disjoint-height source blocks.",
              "records": records, "input_sha256": bindings,
              "scope": "Three archived independently correction-clean h6 literal rows on all 17 grade-six first-h6 source channels, evaluated by exact Python split rotor, right-Q action and full PBW Fhat. The separate C++ jet cross-check and row-rank join are separate receipts."}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), flush=True)


if __name__ == "__main__":
    main()
