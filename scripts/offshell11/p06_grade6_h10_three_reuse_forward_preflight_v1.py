#!/usr/bin/env python3
"""Screen three complete correction-clean h10 rows on grade-six sources."""

import json
from collections import defaultdict

import numpy as np

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_grade10_h12_full21_row0_2_dual_independent_v1 import formal_source, transform
from p06_grade12_h15_h17_pair_rotor_independent_audit import pair_data, selected_radical
from p06_grade14_h2_n1_weight_row_independent_audit import fhat_rows
from p06_grade6_h4_first_jets_v1 import ROOT, P06, MANIFEST, bound, sha

H8_AMBIENT = P06 / "actual-image-curvature-fourform-grade10-h8-corrected-post-h6-five-row-independent-v1.json"
N9_TWO = [P06 / f"actual-image-selector-grade14-h10-n9-{name}-independent-audit.json"
          for name in ("seventh","sixth")]
N9_ONE = [P06 / f"actual-image-curvature-fourform-grade10-h10-h9-n{n}-row1-3-independent-audit-v1.json"
          for n in (1,3,5,7,9)]
OUT = P06 / "actual-image-curvature-fourform-grade6-h10-three-reuse-forward-preflight-v1.json"
H6 = (5,6,7,8,9,10,28,29,30,31,32,33,44,45,46,47,52)
H10 = (1,11,12,13,34,35,36,48,53,55)
ROWS = ((2452,1641),(27031,5739),(1,3))


def main():
    assert not OUT.exists()
    paths = [MANIFEST,H8_AMBIENT]+N9_TWO+N9_ONE
    manifest,ambient,*audits = [json.loads(path.read_text()) for path in paths]
    assert all(item["passed"] for item in (manifest,ambient,*audits))
    assert all(list(row) in ambient["selected_rows"] for row in ROWS[:2])
    assert ambient["ambient_raw_columns_each_row"] == {
        "N1":636,"N3":24484,"N5":186679,"N7":477743}
    for row,receipt in zip(ROWS[:2],audits[:2]):
        assert all(entry["all_rows_zero"] and entry["unit_input_output"] == list(row)
                   for entry in receipt["entries"])
        assert sum(entry["raw_target_weight_columns"] for entry in receipt["entries"]) == 477743
    n1,*later = audits[2:]
    assert n1["rows"][0]["input"] == 1 and n1["rows"][0]["output"] == 3
    assert sum(n1["rows"][0]["raw_weight_counts"]) == 636
    for n,receipt in zip((3,5,7,9),later):
        assert all(entry["all_rows_zero"] and entry["unit_input_output"] == [1,3]
                   for entry in receipt["entries"])
        assert sum(entry["raw_target_weight_columns"] for entry in receipt["entries"]) == {
            3:24484,5:186679,7:477743,9:477743}[n]
    gb = fock.GAMMA.read_bytes()
    assert gb[:8] == b"SQPGATE1"
    gamma = np.frombuffer(gb,dtype="<i2",count=11*32*32,offset=72).astype(np.int64).reshape(11,32,32)
    h = np.eye(32,dtype=np.int64)+gamma[0]@(gamma[1]+gamma[6])
    local = [(int(h[i,i]),int(h[i,16+i]),int(h[16+i,i]),int(h[16+i,16+i]))
             for i in range(16)]
    reverse = fhat_rows({out for _,out in ROWS})
    right = {inp:right_q.right_charge_input(inp) for inp,_ in ROWS}
    signs = pair_data()
    records = []
    for index in H6+H10:
        item = manifest["entries"][index]
        floor,radical,s_order = bound(item)
        assert floor == (6 if index in H6 else 10)
        if floor == 6:
            radical += 2
            s_order += 1
        assert radical+2*s_order == 10
        formal = formal_source(dict(item,theta_degree=item["theta"]))
        sampled,numerator = selected_radical(formal,radical,signs,True)
        assert numerator and sampled["nonzero"] == len(numerator)
        assert all(value%2==0 for value in numerator.values())
        split = {mask:value//2 for mask,value in numerator.items()}
        unit = transform(split,local)
        prepared = fock.terms(sorted(unit.items()))
        after_by_input = {}
        for inp,states in right.items():
            after = defaultdict(int)
            for state,factor in states.items():
                for output,value in fock.source_action(state,prepared).items():
                    after[output] += factor*value
            after_by_input[inp] = {state:value for state,value in after.items() if value}
        values = {f"{inp}:{out}":sum(after_by_input[inp].get(state,0)*factor
                                       for state,factor in reverse[out].items())
                  for inp,out in ROWS}
        records.append({"index":index,"first_height":floor,"radical_degree":radical,
                        "radial_s_order":s_order,"split_terms":len(split),
                        "unit_numerator_terms":len(unit),
                        "after_source_terms":{str(inp):len(value)
                                              for inp,value in after_by_input.items()},
                        "row_numerators":values})
        print(index,len(split),values,flush=True)
    report = {"schema":"p06-grade6-h10-three-reuse-forward-preflight-v1","passed":True,
              "h6_second_jet_indices":list(H6),"h10_first_jet_indices":list(H10),
              "literal_rows":[list(row) for row in ROWS],
              "complete_ambient_h9_correction":"N9+sN7+s^2N5+s^3N3+s^4N1",
              "complete_raw_target_weight_columns_zero_per_row":{
                  "N1":636,"N3":24484,"N5":186679,"N7":477743,"N9":477743},
              "records":records,
              "input_sha256":{str(path.relative_to(ROOT)):sha(path)
                              for path in (*paths,fock.GAMMA,fock.PBW)},
              "scope":"Direct-forward screening of three archived full h9 correction-clean literal target rows on 17 h6 second jets and ten h10 first jets. The h2 channels were eliminated, and h4/h8 channels do not contribute at h10. Independent source/dual replay and joint rank are separate gates."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(sha(OUT),flush=True)


if __name__ == "__main__":
    main()
