#!/usr/bin/env python3
"""Independent full-Fhat replay of s-times-N0 correction second h3 row."""
import hashlib
import json
from collections import defaultdict
from pathlib import Path

import p06_grade24_h3_f1_probe as fock
import p06_selector_n0_two_highest_row_independent_audit as n0
import p06_selector_n1_128_live_total768_unit_rows as inverse_api
import p06_selector_split_to_unit_fock_adapter as rotor_api
import p06_selector_split_to_unit_physical_adapter_audit as physical
import vector_grade14_transverse_scalar_coordinate_charge_dual as join_api

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'docs/11d-offshell-work/P06'
SOURCE=BASE/'actual-image-selector-n0-total768-highest-physical-sources.json'
PRODUCER=BASE/'actual-image-selector-n0-grade20-second-row.json'
OUT=BASE/'actual-image-selector-n0-grade20-second-row-independent-audit.json'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    source=json.loads(SOURCE.read_text());producer=json.loads(PRODUCER.read_text())
    assert producer['passed'] and producer['unit_input_output']==[5864,27070]
    h=rotor_api.load_h();inverse=inverse_api.inverse_phys(5864,h)
    _,join=join_api.read_join()
    states,starts,sizes,offsets,matrix=fock.load_pbw()
    state_index={state:i for i,state in enumerate(states)}
    entries=[]
    for item in source['entries']:
        split_ket=n0.contract(item['typed_free_records'],inverse,join)
        unit=defaultdict(lambda:[0,0])
        for (active,radial),value in split_ket.items():
            for state,coefficient in physical.physical_basis(active,radial,h).items():
                unit[state][0]+=coefficient*value[0]
                unit[state][1]+=coefficient*value[1]
        unit={state:tuple(value) for state,value in unit.items() if value[0] or value[1]}
        assert unit
        image=defaultdict(lambda:[0,0]);checked=0
        for state,value in unit.items():
            index=state_index[state]
            for j in range(sizes[index]):
                target_index=starts[index]+j
                target_state=states[target_index]
                if abs(fock.charge(target_state))!=6:continue
                raw=matrix[offsets[index]+j]
                assert raw%256==0
                factor=raw//256+(660 if target_index==index else 0)
                if factor:
                    image[target_state][0]+=factor*value[0]
                    image[target_state][1]+=factor*value[1]
                    checked+=1
        image={state:tuple(value) for state,value in image.items() if value[0] or value[1]}
        assert not image
        entry={'sector':item['sector'],'split_ket_support':len(split_ket),
               'unit_ket_support':len(unit),'nonzero_Fhat_matrix_terms_checked':checked,
               'full_Fhat_image_support':len(image)}
        assert entry['split_ket_support']==next(e for e in producer['entries'] if e['sector']==item['sector'])['split_ket_support']
        entries.append(entry)
    receipt={'schema':'p06-selector-n0-grade20-second-row-independent-audit-v1',
             'passed':True,'unit_input_output':[5864,27070],
             'entries':entries,
             'scope':'Independent native U_phys and archived full PBW Fhat replay for the second grade20 h3 row. Both N0 highest operators have nonzero ket but full Fhat zero; hence s-times-N0 option contributes no selected row. No N2 or geometric target inference.',
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (SOURCE,PRODUCER,join_api.JOIN,fock.PBW)}}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),entries)

if __name__=='__main__':main()
