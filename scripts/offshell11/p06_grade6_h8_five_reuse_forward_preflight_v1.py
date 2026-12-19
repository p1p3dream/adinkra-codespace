#!/usr/bin/env python3
"""Screen five archived correction-clean h8 rows on grade-six sources."""

import json
from collections import defaultdict

import numpy as np

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_grade10_h12_full21_row0_2_dual_independent_v1 import formal_source, transform
from p06_grade12_h15_h17_pair_rotor_independent_audit import pair_data, selected_radical
from p06_grade14_h2_n1_weight_row_independent_audit import fhat_rows
from p06_grade6_h4_first_jets_v1 import ROOT, P06, MANIFEST, bound, sha

AMBIENT = P06 / "actual-image-curvature-fourform-grade10-h8-corrected-post-h6-five-row-independent-v1.json"
OUT = P06 / "actual-image-curvature-fourform-grade6-h8-five-reuse-forward-preflight-v1.json"
H4 = (14,15,16,17,18,37,38,39,49)
H8 = (2,3,19,20,21,22,40,41,50)


def main():
    assert not OUT.exists()
    manifest, ambient = [json.loads(path.read_text()) for path in (MANIFEST,AMBIENT)]
    assert manifest["passed"] and ambient["passed"]
    rows = [tuple(row) for row in ambient["selected_rows"]]
    assert rows == [(54817,26898),(27031,5739),(2452,1641),(5864,10390),(5864,27070)]
    assert ambient["ambient_raw_columns_each_row"] == {
        "N1":636,"N3":24484,"N5":186679,"N7":477743}
    gb = fock.GAMMA.read_bytes()
    assert gb[:8] == b"SQPGATE1"
    gamma = np.frombuffer(gb,dtype="<i2",count=11*32*32,offset=72).astype(np.int64).reshape(11,32,32)
    h = np.eye(32,dtype=np.int64) + gamma[0] @ (gamma[1]+gamma[6])
    local = [(int(h[i,i]),int(h[i,16+i]),int(h[16+i,i]),int(h[16+i,16+i]))
             for i in range(16)]
    reverse = fhat_rows({out for _,out in rows})
    right = {inp:right_q.right_charge_input(inp) for inp,_ in rows}
    signs = pair_data()
    indices = H4 + H8
    records = []
    for index in indices:
        item = manifest["entries"][index]
        floor, radical, s_order = bound(item)
        assert floor == (4 if index in H4 else 8)
        if floor == 4:
            radical += 2
            s_order += 1
        assert radical + 2*s_order == 8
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
                  for inp,out in rows}
        records.append({"index":index,"first_height":floor,"radical_degree":radical,
                        "radial_s_order":s_order,"split_terms":len(split),
                        "unit_numerator_terms":len(unit),
                        "after_source_terms":{str(inp):len(value)
                                              for inp,value in after_by_input.items()},
                        "row_numerators":values})
        print(index,len(split),values,flush=True)
    report = {"schema":"p06-grade6-h8-five-reuse-forward-preflight-v1","passed":True,
              "h4_second_jet_indices":list(H4),"h8_first_jet_indices":list(H8),
              "literal_rows":[list(row) for row in rows],
              "complete_ambient_h7_correction":"N7+sN5+s^2N3+s^3N1",
              "complete_raw_target_weight_columns_zero_per_row":ambient["ambient_raw_columns_each_row"],
              "records":records,
              "input_sha256":{str(path.relative_to(ROOT)):sha(path)
                              for path in (MANIFEST,AMBIENT,fock.GAMMA,fock.PBW)},
              "scope":"Direct-forward screening of five archived complete h7 correction-clean target rows on nine h4 second jets and nine h8 first jets. The h2 channels were eliminated at h2, and h6 channels do not reappear until h10. Source jets, independent dual checks and joint rank are separate gates; no h8 exclusion is claimed."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(sha(OUT),flush=True)


if __name__ == "__main__":
    main()
