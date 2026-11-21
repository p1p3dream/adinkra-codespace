#!/usr/bin/env python3
"""Nine archived correction-clean h6 rows evaluated on grade-six first jets."""

import json
from collections import defaultdict

import numpy as np

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_grade10_h12_full21_row0_2_dual_independent_v1 import transform
from p06_grade14_h8_q1_dual_target_probe import read
from p06_grade14_h2_n1_weight_row_independent_audit import fhat_rows
from p06_grade6_h4_first_jets_v1 import ROOT, P06, sha

JETS = P06 / "actual-image-curvature-fourform-grade6-h6-first-jets-v1.json"
N1 = P06 / "actual-image-curvature-fourform-grade10-h6-nine-row-n1-ambient-independent-v2.json"
N3 = P06 / "actual-image-curvature-fourform-grade10-h6-nine-row-n3-ambient-independent-v2.json"
N5 = P06 / "actual-image-curvature-fourform-grade10-h6-nine-row-n5-ambient-independent-v3.json"
OUT = P06 / "actual-image-curvature-fourform-grade6-h6-nine-reuse-forward-v1.json"


def main():
    assert not OUT.exists()
    jets, n1, n3, n5 = [json.loads(path.read_text()) for path in (JETS, N1, N3, N5)]
    assert all(item["passed"] for item in (jets, n1, n3, n5))
    rows = [tuple(row) for row in n1["literal_rows"]]
    assert n3["literal_rows"] == n1["literal_rows"] == n5["literal_rows"]
    assert len(rows) == 9 and all(inp == 0 for inp, _ in rows)
    assert [n1["complete_raw_target_weight_columns"],
            n3["complete_raw_target_weight_columns"],
            n5["complete_raw_target_weight_columns"]] == [636, 24484, 186679]
    gb = fock.GAMMA.read_bytes()
    assert gb[:8] == b"SQPGATE1"
    gamma = np.frombuffer(gb, dtype="<i2", count=11*32*32, offset=72).astype(np.int64).reshape(11,32,32)
    h = np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1] + gamma[6])
    local = [(int(h[i,i]), int(h[i,16+i]), int(h[16+i,i]), int(h[16+i,16+i]))
             for i in range(16)]
    reverse = fhat_rows({out for _, out in rows})
    right = right_q.right_charge_input(0)
    bindings = {str(path.relative_to(ROOT)): sha(path)
                for path in (JETS, N1, N3, N5, fock.GAMMA, fock.PBW)}
    records = []
    for item in jets["records"]:
        index = item["index"]
        path = ROOT / item["jet_payload"]
        assert sha(path) == item["jet_payload_sha256"]
        split = read(path, b"P06H06J1")
        unit = transform(split, local)
        prepared = fock.terms(sorted(unit.items()))
        after = defaultdict(int)
        for state, factor in right.items():
            for output, value in fock.source_action(state, prepared).items():
                after[output] += factor * value
        after = {state: value for state, value in after.items() if value}
        values = {str(out): sum(after.get(state, 0) * factor
                                for state, factor in reverse[out].items())
                  for _, out in rows}
        records.append({"index": index, "split_terms": len(split),
                        "unit_numerator_terms": len(unit),
                        "after_source_terms": len(after), "row_numerators": values})
        bindings[str(path.relative_to(ROOT))] = sha(path)
        print(index, len(split), len(unit), values, flush=True)
    report = {"schema": "p06-grade6-h6-nine-reuse-forward-v1", "passed": True,
              "source_indices": [item["index"] for item in records],
              "literal_rows": [list(row) for row in rows],
              "complete_ambient_h5_correction": "N5+sN3+s^2N1",
              "complete_raw_target_weight_columns_zero_per_row": {"N1": 636, "N3": 24484, "N5": 186679},
              "normalization": "Unscaled integer source numerators. Column-specific powers of two are nonzero and preserve row rank.",
              "records": records, "input_sha256": bindings,
              "scope": "Nine previously independent correction-clean literal h6 target rows, evaluated by direct source action on the 17 first-h6 grade-six jets. The row geometry is identical to the archived grade-ten ambient target; no grade-six selector conclusion beyond these necessary rows."}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), flush=True)


if __name__ == "__main__":
    main()
