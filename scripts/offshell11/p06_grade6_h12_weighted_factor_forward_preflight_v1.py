#!/usr/bin/env python3
"""Reuse two archived correction-clean h12 weighted target covectors."""

import json
from collections import defaultdict

import numpy as np

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_grade10_h12_full21_row0_2_dual_independent_v1 import formal_source, transform
from p06_grade12_h15_h17_pair_rotor_independent_audit import pair_data, selected_radical
from p06_grade14_h2_n1_weight_row_independent_audit import fhat_rows
from p06_grade6_h4_first_jets_v1 import ROOT, P06, MANIFEST, bound, sha

FACTOR = P06 / "actual-image-curvature-fourform-grade10-h12-corrected-image-factor-necessary-binder-v1.json"
PREFLIGHT = {sign:P06 / f"actual-image-curvature-fourform-grade10-h12-corrected-image-factor-n11-{sign}-preflight-v1.json"
             for sign in ("plus","minus")}
OUT = P06 / "actual-image-curvature-fourform-grade6-h12-weighted-factor-forward-preflight-v1.json"
H4 = (14,15,16,17,18,37,38,39,49)
H8 = (2,3,19,20,21,22,40,41,50)
H12 = (0,4,23,24,42,51,54)


def main():
    assert not OUT.exists()
    manifest,factor = [json.loads(path.read_text()) for path in (MANIFEST,FACTOR)]
    assert manifest["passed"] and factor["passed"]
    reverse = {}
    rows = None
    for sign,path in PREFLIGHT.items():
        pre = json.loads(path.read_text())
        assert pre["passed"] and pre["all_sectors_zero"] and pre["branch"]==sign
        branch = factor["branches"][sign]
        assert branch["complete_ambient_raw_columns"]==1353964
        assert all(int(k) in (1,3,5,7,9,11) for k in branch["complete_ambient_h11_sectors"])
        assert pre["primitive_weights"]==branch["primitive_integer_target_weights"]
        assert pre["literal_rows"]==branch["literal_rows"]
        if rows is None:
            rows = [tuple(row) for row in pre["literal_rows"]]
        else:
            assert rows == [tuple(row) for row in pre["literal_rows"]]
        assert rows == [(0,296),(0,386),(0,872),(0,920),(0,962),
                        (0,1976),(0,2018),(0,32771),(1,282)]
        fhat = fhat_rows({out for _,out in rows})
        independent = {0:defaultdict(int),1:defaultdict(int)}
        for (inp,out),weight in zip(rows,pre["primitive_weights"]):
            for state,value in fhat[out].items():
                independent[inp][state] += weight*value
        reverse[sign] = {inp:{state:value for state,value in values.items() if value}
                         for inp,values in independent.items()}
        expected = {int(inp):{int(state):int(value) for state,value in entries}
                    for inp,entries in pre["full_pbw_reverse_by_input"].items()}
        assert reverse[sign] == expected
    gb = fock.GAMMA.read_bytes()
    assert gb[:8]==b"SQPGATE1"
    gamma = np.frombuffer(gb,dtype="<i2",count=11*32*32,offset=72).astype(np.int64).reshape(11,32,32)
    h = np.eye(32,dtype=np.int64)+gamma[0]@(gamma[1]+gamma[6])
    local = [(int(h[i,i]),int(h[i,16+i]),int(h[16+i,i]),int(h[16+i,16+i]))
             for i in range(16)]
    right = {inp:right_q.right_charge_input(inp) for inp in (0,1)}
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
        after_by_input = {}
        for inp,states in right.items():
            after = defaultdict(int)
            for state,factor0 in states.items():
                for output,value in fock.source_action(state,prepared).items():
                    after[output] += factor0*value
            after_by_input[inp] = {state:value for state,value in after.items() if value}
        weighted = {sign:str(sum(after_by_input[inp].get(state,0)*value
                                 for inp,reverse0 in reverse[sign].items()
                                 for state,value in reverse0.items()))
                    for sign in ("plus","minus")}
        records.append({"index":index,"first_height":floor,"radical_degree":radical,
                        "radial_s_order":s_order,"split_terms":len(split),
                        "unit_numerator_terms":len(unit),
                        "after_source_terms":{str(inp):len(values)
                                              for inp,values in after_by_input.items()},
                        "weighted_source_numerators":weighted})
        print(index,len(split),weighted,flush=True)
    report = {"schema":"p06-grade6-h12-weighted-factor-forward-preflight-v1","passed":True,
              "h4_third_jet_indices":list(H4),"h8_second_jet_indices":list(H8),
              "h12_first_jet_indices":list(H12),
              "literal_rows":[list(row) for row in rows],
              "complete_ambient_h11_correction":"N11+sN9+s^2N7+s^3N5+s^4N3+s^5N1",
              "complete_raw_target_weight_columns_zero_per_branch":1353964,
              "records":records,
              "input_sha256":{str(path.relative_to(ROOT)):sha(path)
                              for path in (MANIFEST,FACTOR,*PREFLIGHT.values(),fock.GAMMA,fock.PBW)},
              "scope":"Direct-forward grade-six response of two branch-specific archived nine-literal-row h12 target covectors, each independently certified zero on all six h11 ambient correction sectors. This is a source screen; independent dual comparison and joint rank are separate gates."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(sha(OUT),flush=True)


if __name__=="__main__":
    main()
