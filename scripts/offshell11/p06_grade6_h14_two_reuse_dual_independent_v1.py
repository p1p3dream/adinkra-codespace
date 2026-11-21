#!/usr/bin/env python3
"""Independent source-jet and dual-target audit of two h14 rows."""

import json
from collections import defaultdict

import numpy as np

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_grade10_h12_full21_row0_2_dual_independent_v1 import formal_source, transform
from p06_grade14_h8_q1_dual_target_probe import allowed_masks
from p06_grade12_h15_h17_pair_rotor_independent_audit import pair_data, selected_radical
from p06_grade6_h4_first_jets_v1 import ROOT, P06, MANIFEST, bound, sha

FORWARD = P06 / "actual-image-curvature-fourform-grade6-h14-two-reuse-forward-preflight-v1.json"
OUT = P06 / "actual-image-curvature-fourform-grade6-h14-two-reuse-dual-independent-v1.json"
H6 = (5,6,7,8,9,10,28,29,30,31,32,33,44,45,46,47,52)
H10 = (1,11,12,13,34,35,36,48,53,55)


def main():
    assert not OUT.exists()
    manifest,forward = [json.loads(path.read_text()) for path in (MANIFEST,FORWARD)]
    assert manifest["passed"] and forward["passed"]
    assert tuple(forward["h6_third_jet_indices"]) == H6
    assert tuple(forward["h10_second_jet_indices"]) == H10
    rows = [tuple(row) for row in forward["literal_rows"]]
    assert rows == [(2452,1641),(27031,5739)]
    gb = fock.GAMMA.read_bytes()
    assert gb[:8] == b"SQPGATE1"
    gamma = np.frombuffer(gb,dtype="<i2",count=11*32*32,offset=72).astype(np.int64).reshape(11,32,32)
    h = np.eye(32,dtype=np.int64)+gamma[0]@(gamma[1]+gamma[6])
    local = [(int(h[i,i]),int(h[i,16+i]),int(h[16+i,i]),int(h[16+i,16+i]))
             for i in range(16)]
    transpose = [(a,c,b,d) for a,b,c,d in local]
    signs = pair_data()
    groups = defaultdict(list)
    jet_checks = []
    for item in forward["records"]:
        index = item["index"]
        source = manifest["entries"][index]
        floor,radical,s_order = bound(source)
        increase = (14-floor)//4
        radical += 2*increase
        s_order += increase
        assert (floor,radical,s_order) == (
            item["first_height"],item["radical_degree"],item["radial_s_order"])
        formal = formal_source(dict(source,theta_degree=source["theta"]))
        # The two rotor conventions differ by (-1)^(formal_degree/2):
        # every degree in this h14 block is 2 mod 4.
        phase = -1 if (source["formal_degree"]//2)&1 else 1
        numerator = {mask:phase*value for mask,value in
                     transform(formal,local,radical_filter=radical).items()}
        sampled,pair_numerator = selected_radical(formal,radical,signs,True)
        assert sampled["nonzero"] == len(numerator) and pair_numerator == numerator
        assert numerator and all(value%2==0 for value in numerator.values())
        jet = {mask:value//2 for mask,value in numerator.items()}
        assert len(jet) == item["split_terms"]
        groups[(source["formal_degree"],radical)].append((index,jet))
        jet_checks.append({"index":index,"formal_terms":len(formal),
                           "split_terms":len(jet),"first_cell":list(min(jet.items()))})
        print("jet",index,len(jet),flush=True)
    assert {key:len(value) for key,value in groups.items()} == {
        (22,12):1,(18,10):9,(14,8):9,(10,6):5,(6,4):2,(2,2):1}
    states,starts,sizes,offsets,matrix = fock.load_pbw()
    wanted = {out for _,out in rows}
    reverse = {out:[] for out in wanted}
    for index,state in enumerate(states):
        for j in range(sizes[index]):
            out_index = starts[index]+j
            out = states[out_index]
            if out not in wanted:
                continue
            raw = matrix[offsets[index]+j]
            assert raw%256==0
            factor = raw//256+(660 if out_index==index else 0)
            if factor:
                reverse[out].append((state,factor))
    expected = {item["index"]:item["row_numerators"] for item in forward["records"]}
    row_checks = []
    for inp,out in rows:
        right = right_q.right_charge_input(inp)
        values,supports = {},{}
        for (degree,radical),sources in sorted(groups.items()):
            functional = defaultdict(int)
            for state,right_factor in right.items():
                for intermediate,fhat_factor in reverse[out]:
                    for mask in allowed_masks(state,intermediate,degree):
                        coefficient = fock.source_action(state,fock.terms([(mask,1)])).get(intermediate,0)
                        if coefficient:
                            functional[mask] += right_factor*fhat_factor*coefficient
            functional = {mask:value for mask,value in functional.items() if value}
            dual = transform(functional,transpose,radical_filter=radical)
            supports[f"d{degree}n{radical}"] = [len(functional),len(dual)]
            for index,jet in sources:
                value = sum(jet.get(mask,0)*coefficient for mask,coefficient in dual.items())
                assert value == expected[index][f"{inp}:{out}"], (
                    inp,out,index,value,expected[index][f"{inp}:{out}"])
                values[str(index)] = value
        assert len(values) == 27
        row_checks.append({"input":inp,"output":out,"functional_supports":supports,
                           "source_values":values})
        print("row",inp,out,supports,flush=True)
    report = {"schema":"p06-grade6-h14-two-reuse-dual-independent-v1","passed":True,
              "literal_rows":[list(row) for row in rows],
              "all_54_source_cells_forward_dual_equal":True,
              "jet_checks":jet_checks,"row_checks":row_checks,
              "input_sha256":{str(path.relative_to(ROOT)):sha(path)
                              for path in (MANIFEST,FORWARD,fock.GAMMA,fock.PBW)},
              "scope":"Independent direct exterior rotor from formal sources to h14 jets, then reverse-PBW/right-Q dual functionals with transpose exterior rotor. All 54 exact source-row numerators match separate direct-forward action. The ambient correction certificates are inherited from the forward receipt."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(sha(OUT),flush=True)


if __name__ == "__main__":
    main()
