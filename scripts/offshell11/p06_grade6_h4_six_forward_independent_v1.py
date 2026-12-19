#!/usr/bin/env python3
"""Independent direct-forward replay of six selected grade-six h4 rows."""

import hashlib
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_grade10_h12_full21_row0_2_dual_independent_v1 import transform
from p06_grade14_h8_q1_dual_target_probe import read
from p06_grade14_h2_n1_weight_row_independent_audit import fhat_rows

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
JETS = P06 / "actual-image-curvature-fourform-grade6-h4-first-jets-v1.json"
SIX = P06 / "actual-image-curvature-fourform-grade6-h4-six-reuse-dual-target-v1.json"
FIVE = P06 / "actual-image-curvature-fourform-grade6-h4-five-reuse-dual-target-v1.json"
OUT = P06 / "actual-image-curvature-fourform-grade6-h4-six-forward-independent-v1.json"
ROWS = ((0,1976),(0,2018),(54817,26898),(27031,5739),(6169,5739),(46241,27058))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    jets,six,five = [json.loads(path.read_text()) for path in (JETS,SIX,FIVE)]
    assert all(item["passed"] for item in (jets,six,five))
    assert jets["h4_possible_indices_after_h2"] == [14,15,16,17,18,37,38,39,49]
    expected = {(row["input"],row["output"]):row["source_values"]
                for row in six["rows"]+five["rows"]}
    gamma_blob = fock.GAMMA.read_bytes()
    assert gamma_blob[:8] == b"SQPGATE1"
    gamma = np.frombuffer(gamma_blob,dtype="<i2",count=11*32*32,offset=72).astype(np.int64).reshape(11,32,32)
    h = np.eye(32,dtype=np.int64)+gamma[0]@(gamma[1]+gamma[6])
    local = [(int(h[i,i]),int(h[i,16+i]),int(h[16+i,i]),int(h[16+i,16+i]))
             for i in range(16)]
    reverse = fhat_rows({output for _,output in ROWS})
    right = {inp:right_q.right_charge_input(inp) for inp,_ in ROWS}
    bindings = {str(path.relative_to(ROOT)):sha(path)
                for path in (JETS,SIX,FIVE,fock.GAMMA,fock.PBW)}
    records = []
    for item in jets["records"]:
        index = item["index"]
        path = ROOT / item["jet_payload"]
        assert sha(path) == item["jet_payload_sha256"]
        split = read(path,b"P06H06J1")
        unit = transform(split,local)
        assert unit
        prepared = fock.terms(sorted(unit.items()))
        after_by_input = {}
        for inp in right:
            after = defaultdict(int)
            for state,factor in right[inp].items():
                for output,value in fock.source_action(state,prepared).items():
                    after[output] += factor*value
            after_by_input[inp] = {state:value for state,value in after.items() if value}
        values = {}
        for inp,out in ROWS:
            numerator = sum(after_by_input[inp].get(state,0)*factor
                            for state,factor in reverse[out].items())
            assert numerator == expected[inp,out][str(index)],(index,inp,out,numerator)
            values[f"{inp}:{out}"] = numerator
        records.append({"index":index,"split_terms":len(split),
                        "unit_numerator_terms":len(unit),
                        "after_source_terms":{str(inp):len(value)
                                              for inp,value in after_by_input.items()},
                        "six_forward_numerators":values})
        bindings[str(path.relative_to(ROOT))] = sha(path)
        print(index,len(split),len(unit),values,flush=True)
    report = {"schema":"p06-grade6-h4-six-forward-independent-v1","passed":True,
              "source_indices":[item["index"] for item in records],
              "selected_rows":[list(pair) for pair in ROWS],
              "all_54_forward_dual_cells_equal":True,
              "records":records,"input_sha256":bindings,
              "scope":"Independent direct split-to-unit rotor, right-Q source action and full PBW Fhat replay on all nine h4 source jets and six rank-gaining literal rows. All 54 numerators equal the separate dual calculation. Ambient correction certificates and C_sigma rank join are bound separately."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(sha(OUT),flush=True)


if __name__ == "__main__":
    main()
