#!/usr/bin/env python3
"""Independent native-Morita N0 selected-input contraction audit."""
import hashlib
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import p06_selector_split_to_unit_fock_adapter as rotor_api
import vector_grade14_transverse_scalar_coordinate_charge_dual as join_api

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'docs/11d-offshell-work/P06'
SOURCE=BASE/'actual-image-selector-n0-total768-highest-physical-sources.json'
PRODUCER=BASE/'actual-image-selector-n0-two-highest-target-row.json'
OUT=BASE/'actual-image-selector-n0-two-highest-row-independent-audit.json'

def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()

def cmul(x,y): return (x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0])

def contract(records,split_input,join):
    out=defaultdict(lambda:[Fraction(0),Fraction(0)])
    for active,radial in split_input:
        scalar=split_input[(active,radial)]
        dual=active^255
        phase=-1 if (active&0xaa).bit_count()%2 else 1
        for l,r,re,im in records:
            y=join[r].get(dual)
            if y is None: continue
            value=cmul((re,im),y)
            for left_active,z in join[l].items():
                product=cmul(value,z)
                cell=out[(left_active,radial)]
                cell[0]+=scalar*phase*product[0]
                cell[1]+=scalar*phase*product[1]
    return {k:tuple(v) for k,v in out.items() if v[0] or v[1]}

def main():
    source=json.loads(SOURCE.read_text());producer=json.loads(PRODUCER.read_text())
    assert source['passed'] and producer['passed']
    rotor=rotor_api.load_h()
    inverse=rotor_api.inverse_unit_state(54817,rotor)
    split_input={(a,r):(-v if (a.bit_count()*r.bit_count())%2 else v)
                 for (a,r),v in inverse.items()}
    assert len(split_input)==32
    _,join=join_api.read_join()
    controls={'84x128':(61,0),'128x84':(39,0)}
    entries=[]
    for item in source['entries']:
        sector=item['sector'];records=item['typed_free_records']
        zero=contract(records,split_input,join)
        assert not zero
        control=contract(records,{controls[sector]:Fraction(1)},join)
        assert control
        entries.append({'sector':sector,'typed_records':len(records),
                        'unit_input_split_inverse_support':len(split_input),
                        'selected_input_split_ket_support':len(zero),
                        'positive_control_split_input':list(controls[sector]),
                        'positive_control_split_ket_support':len(control),
                        'positive_control_first':[*min(control),*[str(x) for x in control[min(control)]]],
                        'producer_match': next(e for e in producer['entries'] if e['sector']==sector)['split_ket_support']==0})
    receipt={'schema':'p06-selector-n0-two-highest-row-independent-audit-v1',
             'passed':True,'entries':entries,
             'geometric_target_row':producer['geometric_K2_target_coefficient'],
             'scope':'Independent complex-pair C_F J^-1 contraction on literal unit input54817, native U_phys inverse, N0 radial identity. Both ambient type768 highest corrections have zero source ket before Fhat; positive split controls nonzero. Grade20 selector conclusion still requires exact height/Spin9 highest and target normalization audit.',
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (SOURCE,PRODUCER,join_api.JOIN)}}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),entries)

if __name__=='__main__':main()
