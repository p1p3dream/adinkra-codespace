#!/usr/bin/env python3
"""Screen two archived complete correction-clean h14 rows on grade six."""

import json
from collections import defaultdict

import numpy as np

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_grade10_h12_full21_row0_2_dual_independent_v1 import formal_source, transform
from p06_grade12_h15_h17_pair_rotor_independent_audit import pair_data, selected_radical
from p06_grade14_h2_n1_weight_row_independent_audit import fhat_rows
from p06_grade6_h4_first_jets_v1 import ROOT, P06, MANIFEST, bound, sha

AMBIENT=P06/"actual-image-curvature-fourform-grade10-h14-two-row-necessary-independent-v1.json"
NEW={
    (2452,1641,11):P06/"actual-image-curvature-fourform-grade10-h14-h13-n11-row2452-1641-independent-audit-v2.json",
    (2452,1641,13):P06/"actual-image-curvature-fourform-grade10-h14-h13-n13-row2452-1641-independent-audit-v2.json",
    (27031,5739,11):P06/"actual-image-curvature-fourform-grade10-h14-h13-n11-row27031-5739-independent-audit-v2.json",
    (27031,5739,13):P06/"actual-image-curvature-fourform-grade10-h14-h13-n13-row27031-5739-independent-audit-v2.json",
}
OUT=P06/"actual-image-curvature-fourform-grade6-h14-two-reuse-forward-preflight-v1.json"
H6=(5,6,7,8,9,10,28,29,30,31,32,33,44,45,46,47,52)
H10=(1,11,12,13,34,35,36,48,53,55)
ROWS=((2452,1641),(27031,5739))


def main():
    assert not OUT.exists()
    manifest,ambient=[json.loads(path.read_text()) for path in (MANIFEST,AMBIENT)]
    assert manifest["passed"] and ambient["passed"]
    assert ambient["new_h13_raw_weight_counts_each_row"]=={"N11":186679,"N13":24484}
    for (inp,out,n),path in NEW.items():
        audit=json.loads(path.read_text())
        assert audit["passed"]
        assert all(entry["all_rows_zero"] and entry["unit_input_output"]==[inp,out]
                   for entry in audit["entries"])
        assert sum(entry["raw_target_weight_columns"] for entry in audit["entries"])=={
            11:186679,13:24484}[n]
    gb=fock.GAMMA.read_bytes()
    assert gb[:8]==b"SQPGATE1"
    gamma=np.frombuffer(gb,dtype="<i2",count=11*32*32,offset=72).astype(np.int64).reshape(11,32,32)
    h=np.eye(32,dtype=np.int64)+gamma[0]@(gamma[1]+gamma[6])
    local=[(int(h[i,i]),int(h[i,16+i]),int(h[16+i,i]),int(h[16+i,16+i]))
           for i in range(16)]
    reverse=fhat_rows({out for _,out in ROWS})
    right={inp:right_q.right_charge_input(inp) for inp,_ in ROWS}
    signs=pair_data()
    records=[]
    for index in H6+H10:
        item=manifest["entries"][index]
        floor,radical,s_order=bound(item)
        assert floor==(6 if index in H6 else 10)
        increase=(14-floor)//4
        radical+=2*increase
        s_order+=increase
        assert radical+2*s_order==14
        formal=formal_source(dict(item,theta_degree=item["theta"]))
        sampled,numerator=selected_radical(formal,radical,signs,True)
        assert numerator and sampled["nonzero"]==len(numerator)
        assert all(value%2==0 for value in numerator.values())
        split={mask:value//2 for mask,value in numerator.items()}
        unit=transform(split,local)
        prepared=fock.terms(sorted(unit.items()))
        after_by_input={}
        for inp,states in right.items():
            after=defaultdict(int)
            for state,factor in states.items():
                for output,value in fock.source_action(state,prepared).items():
                    after[output]+=factor*value
            after_by_input[inp]={state:value for state,value in after.items() if value}
        values={f"{inp}:{out}":sum(after_by_input[inp].get(state,0)*factor
                                    for state,factor in reverse[out].items())
                for inp,out in ROWS}
        records.append({"index":index,"first_height":floor,"radical_degree":radical,
                        "radial_s_order":s_order,"split_terms":len(split),
                        "unit_numerator_terms":len(unit),
                        "after_source_terms":{str(inp):len(values)
                                              for inp,values in after_by_input.items()},
                        "row_numerators":values})
        print(index,len(split),values,flush=True)
    report={"schema":"p06-grade6-h14-two-reuse-forward-preflight-v1","passed":True,
            "h6_third_jet_indices":list(H6),"h10_second_jet_indices":list(H10),
            "literal_rows":[list(row) for row in ROWS],
            "complete_ambient_h13_correction":"N13+sN11+s^2N9+s^3N7+s^4N5+s^5N3+s^6N1",
            "new_raw_target_weight_columns_zero_per_row":{"N11":186679,"N13":24484},
            "lower_N1_to_N9_zero_inherited_from_h10":True,
            "records":records,
            "input_sha256":{str(path.relative_to(ROOT)):sha(path)
                            for path in (MANIFEST,AMBIENT,*NEW.values(),fock.GAMMA,fock.PBW)},
            "scope":"Direct-forward screening of two archived full h13 correction-clean literal target rows on 17 h6 third jets and ten h10 second jets. The lower N1/N3/N5/N7/N9 zeros are inherited from the same literal h10 rows; N11/N13 have separate independent replays. Independent source/dual comparison and joint rank are separate gates."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(sha(OUT),flush=True)


if __name__=="__main__":
    main()
