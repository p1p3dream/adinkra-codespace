#!/usr/bin/env python3
"""Independent U_phys right-Morita row check on all ten 128-sector highest lines."""
import hashlib
import json
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'scripts/offshell11'))
import p06_selector_n1_128_live_unit_rows_independent_audit as independent
import p06_selector_split_to_unit_fock_adapter as raw
import vector_grade14_transverse_scalar_coordinate_charge_dual as split
import p06_grade24_h3_f1_probe as pbw_api

BASE=ROOT/'docs/11d-offshell-work/P06'
SOURCE=BASE/'actual-image-selector-n1-128-all10-total768-physical-source.json'
PRODUCER=BASE/'actual-image-selector-n1-128-all10-target-row.json'
OUT=BASE/'actual-image-selector-n1-128-all10-row-independent-audit.json'

def main():
    data=json.loads(SOURCE.read_text());expected=json.loads(PRODUCER.read_text())
    rotor=raw.load_h();_,join=split.read_join();pbw=pbw_api.load_pbw()
    inverse={v:i for i,v in enumerate(pbw[0])}
    rows=[]
    for item,old in zip(data['entries'],expected['entries']):
        r=independent.selected_unit_input(item['free_records'],54817,rotor,join,pbw,inverse,
                                          morita_parity=-1)
        assert r['split_ket_support']==r['unit_ket_support']==0
        assert r['Fhat_support']==[0,0]
        assert r['selected_rows']['26898']==[0,0]
        assert old['split_ket_support']==0
        rows.append({'seed_index':item['seed_index'],'free_records':len(item['free_records']),
                     'inverse_input_support':r['inverse_support'],
                     'split_ket_support':r['split_ket_support']})
    assert len(rows)==10
    result={'schema':'p06-selector-n1-128-all10-row-independent-audit-v1',
            'passed':True,'source_sha256':hashlib.sha256(SOURCE.read_bytes()).hexdigest(),
            'producer_sha256':hashlib.sha256(PRODUCER.read_bytes()).hexdigest(),
            'unit_input_output':[54817,26898],'all_ten_split_kets_zero':True,'entries':rows,
            'scope':'Separate explicit C_F J^-1 rank-one contraction and U_phys input transport of all ten saved typed physical128 total768 highest sources. Vanishing is before Fhat and independent of C constraints, but O-integral null-leading liftability and other physical sectors remain open.'}
    OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(hashlib.sha256(OUT.read_bytes()).hexdigest(),len(rows))

if __name__=='__main__':main()
