#!/usr/bin/env python3
"""Screen the archived complete correction-clean h12 row 0-to-2."""

import json
from collections import defaultdict

import numpy as np

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_grade10_h12_full21_row0_2_dual_independent_v1 import formal_source, transform
from p06_grade12_h15_h17_pair_rotor_independent_audit import pair_data, selected_radical
from p06_grade14_h2_n1_weight_row_independent_audit import fhat_rows
from p06_grade6_h4_first_jets_v1 import ROOT, P06, MANIFEST, bound, sha

AMBIENT = P06 / "actual-image-curvature-fourform-grade10-h12-row0-2-necessary-independent-audit-v1.json"
CORRECTIONS = {n:P06 / f"actual-image-curvature-fourform-grade10-h12-h11-n{n}-row0-2-independent-audit-v1.json"
               for n in (1,3,5,7,9,11)}
OUT = P06 / "actual-image-curvature-fourform-grade6-h12-row0-2-forward-preflight-v1.json"
H4 = (14,15,16,17,18,37,38,39,49)
H8 = (2,3,19,20,21,22,40,41,50)
H12 = (0,4,23,24,42,51,54)
ROW = (0,2)


def main():
    assert not OUT.exists()
    manifest,ambient = [json.loads(path.read_text()) for path in (MANIFEST,AMBIENT)]
    assert manifest["passed"] and ambient["passed"]
    counts = {1:636,3:24484,5:186679,7:477743,9:477743,11:186679}
    for n,path in CORRECTIONS.items():
        audit = json.loads(path.read_text())
        assert audit["passed"] and sha(path) == ambient["all_six_ambient_corrections"][str(n)]
        if n==1:
            assert audit["rows"][0]["input"]==0 and audit["rows"][0]["output"]==2
            assert sum(audit["rows"][0]["raw_weight_counts"])==counts[n]
        else:
            assert all(entry["all_rows_zero"] and entry["unit_input_output"]==[0,2]
                       for entry in audit["entries"])
            assert sum(entry["raw_target_weight_columns"] for entry in audit["entries"])==counts[n]
    gb = fock.GAMMA.read_bytes()
    assert gb[:8]==b"SQPGATE1"
    gamma = np.frombuffer(gb,dtype="<i2",count=11*32*32,offset=72).astype(np.int64).reshape(11,32,32)
    h = np.eye(32,dtype=np.int64)+gamma[0]@(gamma[1]+gamma[6])
    local = [(int(h[i,i]),int(h[i,16+i]),int(h[16+i,i]),int(h[16+i,16+i]))
             for i in range(16)]
    reverse = fhat_rows({2})[2]
    right = right_q.right_charge_input(0)
    signs = pair_data()
    records = []
    for index in H4+H8+H12:
        item = manifest["entries"][index]
        floor,radical,s_order = bound(item)
        assert floor == (4 if index in H4 else 8 if index in H8 else 12)
        if floor<12:
            increase = (12-floor)//4
            radical += 2*increase
            s_order += increase
        assert radical+2*s_order==12
        formal = formal_source(dict(item,theta_degree=item["theta"]))
        sampled,numerator = selected_radical(formal,radical,signs,True)
        assert numerator and sampled["nonzero"]==len(numerator)
        assert all(value%2==0 for value in numerator.values())
        split = {mask:value//2 for mask,value in numerator.items()}
        unit = transform(split,local)
        prepared = fock.terms(sorted(unit.items()))
        after = defaultdict(int)
        for state,factor in right.items():
            for output,value in fock.source_action(state,prepared).items():
                after[output] += factor*value
        value = sum(after.get(state,0)*factor for state,factor in reverse.items())
        records.append({"index":index,"first_height":floor,"radical_degree":radical,
                        "radial_s_order":s_order,"split_terms":len(split),
                        "unit_numerator_terms":len(unit),"after_source_terms":len(after),
                        "row_numerator":value})
        print(index,len(split),value,flush=True)
    report = {"schema":"p06-grade6-h12-row0-2-forward-preflight-v1","passed":True,
              "h4_third_jet_indices":list(H4),"h8_second_jet_indices":list(H8),
              "h12_first_jet_indices":list(H12),"literal_row":[0,2],
              "complete_ambient_h11_correction":"N11+sN9+s^2N7+s^3N5+s^4N3+s^5N1",
              "complete_raw_target_weight_columns_zero":{str(k):v for k,v in counts.items()},
              "records":records,
              "input_sha256":{str(path.relative_to(ROOT)):sha(path)
                              for path in (MANIFEST,AMBIENT,*CORRECTIONS.values(),fock.GAMMA,fock.PBW)},
              "scope":"Direct-forward screening of one archived complete h11 correction-clean literal row on nine h4 third jets, nine h8 second jets and seven h12 first jets. Independent source/dual replay and joint rank are separate gates."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(sha(OUT),flush=True)


if __name__=="__main__":
    main()
