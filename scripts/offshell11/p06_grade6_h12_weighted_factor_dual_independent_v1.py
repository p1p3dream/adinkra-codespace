#!/usr/bin/env python3
"""Independent dual replay of both h12 weighted grade-six target covectors."""

import json
from collections import defaultdict

import numpy as np

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_grade10_h12_full21_row0_2_dual_independent_v1 import formal_source, transform
from p06_grade12_h15_h17_pair_rotor_independent_audit import pair_data, selected_radical
from p06_grade14_h8_q1_dual_target_probe import allowed_masks
from p06_grade6_h4_first_jets_v1 import ROOT, P06, MANIFEST, bound, sha

FORWARD = P06 / "actual-image-curvature-fourform-grade6-h12-weighted-factor-forward-preflight-v1.json"
PREFLIGHT = {sign:P06 / f"actual-image-curvature-fourform-grade10-h12-corrected-image-factor-n11-{sign}-preflight-v1.json"
             for sign in ("plus","minus")}
OUT = P06 / "actual-image-curvature-fourform-grade6-h12-weighted-factor-dual-independent-v1.json"
H4 = (14,15,16,17,18,37,38,39,49)
H8 = (2,3,19,20,21,22,40,41,50)
H12 = (0,4,23,24,42,51,54)


def main():
    assert not OUT.exists()
    manifest,forward = [json.loads(path.read_text()) for path in (MANIFEST,FORWARD)]
    assert manifest["passed"] and forward["passed"]
    assert tuple(forward["h4_third_jet_indices"])==H4
    assert tuple(forward["h8_second_jet_indices"])==H8
    assert tuple(forward["h12_first_jet_indices"])==H12
    gb=fock.GAMMA.read_bytes()
    assert gb[:8]==b"SQPGATE1"
    gamma=np.frombuffer(gb,dtype="<i2",count=11*32*32,offset=72).astype(np.int64).reshape(11,32,32)
    h=np.eye(32,dtype=np.int64)+gamma[0]@(gamma[1]+gamma[6])
    local=[(int(h[i,i]),int(h[i,16+i]),int(h[16+i,i]),int(h[16+i,16+i]))
           for i in range(16)]
    transpose=[(a,c,b,d) for a,b,c,d in local]
    pair_signs=pair_data()
    groups=defaultdict(list)
    jet_checks=[]
    for item in forward["records"]:
        index=item["index"]
        source=manifest["entries"][index]
        floor,radical,s_order=bound(source)
        if floor<12:
            increase=(12-floor)//4
            radical+=2*increase
            s_order+=increase
        assert (floor,radical,s_order)==(
            item["first_height"],item["radical_degree"],item["radial_s_order"])
        formal=formal_source(dict(source,theta_degree=source["theta"]))
        phase=-1 if (source["formal_degree"]//2)&1 else 1
        numerator={mask:phase*value for mask,value in
                   transform(formal,local,radical_filter=radical).items()}
        sampled,pair_numerator=selected_radical(formal,radical,pair_signs,True)
        assert sampled["nonzero"]==len(numerator) and pair_numerator==numerator
        assert numerator and all(value%2==0 for value in numerator.values())
        jet={mask:value//2 for mask,value in numerator.items()}
        assert len(jet)==item["split_terms"]
        groups[(source["formal_degree"],radical)].append((index,jet))
        jet_checks.append({"index":index,"formal_terms":len(formal),
                           "split_terms":len(jet),"first_cell":list(min(jet.items()))})
        print("jet",index,len(jet),flush=True)
    assert {key:len(value) for key,value in groups.items()}=={
        (24,12):1,(20,10):3,(16,8):11,(12,6):6,(8,4):3,(4,2):1}
    expected={item["index"]:item["weighted_source_numerators"]
              for item in forward["records"]}
    branch_checks={}
    for sign,path in PREFLIGHT.items():
        pre=json.loads(path.read_text())
        assert pre["passed"] and pre["branch"]==sign
        reverse={int(inp):{int(state):int(value) for state,value in entries}
                 for inp,entries in pre["full_pbw_reverse_by_input"].items()}
        values,supports={},{}
        for (degree,radical),sources in sorted(groups.items()):
            functional=defaultdict(int)
            for inp,reversed_rows in reverse.items():
                for state,right_factor in right_q.right_charge_input(inp).items():
                    for intermediate,fhat_factor in reversed_rows.items():
                        for mask in allowed_masks(state,intermediate,degree):
                            coefficient=fock.source_action(state,fock.terms([(mask,1)])).get(intermediate,0)
                            if coefficient:
                                functional[mask]+=right_factor*fhat_factor*coefficient
            functional={mask:value for mask,value in functional.items() if value}
            dual=transform(functional,transpose,radical_filter=radical)
            supports[f"d{degree}n{radical}"]=[len(functional),len(dual)]
            for index,jet in sources:
                value=sum(jet.get(mask,0)*coefficient for mask,coefficient in dual.items())
                assert str(value)==expected[index][sign],(sign,index,value,expected[index][sign])
                values[str(index)]=str(value)
        assert len(values)==25
        branch_checks[sign]={"source_values":values,"functional_supports":supports}
        print(sign,supports,flush=True)
    report={"schema":"p06-grade6-h12-weighted-factor-dual-independent-v1","passed":True,
            "all_50_source_cells_forward_dual_equal":True,
            "jet_checks":jet_checks,"branches":branch_checks,
            "input_sha256":{str(path.relative_to(ROOT)):sha(path)
                            for path in (MANIFEST,FORWARD,*PREFLIGHT.values(),fock.GAMMA,fock.PBW)},
            "scope":"Independent exact formal-to-split rotor with degree-dependent phase checked against the pair rotor, followed by reverse-PBW/right-Q dual evaluation of both branch-specific correction-clean h12 weighted target covectors. All 50 source numerators match direct forward action."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(sha(OUT),flush=True)


if __name__=="__main__":
    main()
