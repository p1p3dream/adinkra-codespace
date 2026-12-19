#!/usr/bin/env python3
"""Independent physical84-left16 selected U_phys operator-column replay."""
import hashlib
import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'scripts/offshell11'))
import p06_selector_n1_84_left16_right84_unit_rows as producer
import p06_selector_n1_128_live_unit_rows_independent_audit as audit
import p06_grade18_h3_type768_highest as action
import p06_grade24_h3_type768_physical_source as adapter
import p06_selector_split_to_unit_fock_adapter as raw
import p06_grade24_h3_f1_probe as pbw_api
import vector_grade14_transverse_scalar_coordinate_charge_dual as split
from itertools import combinations

BASE=ROOT/'docs/11d-offshell-work/P06'
INPUT=BASE/'actual-image-selector-n1-84-left16-right84-unit-rows.json'
OUT=BASE/'actual-image-selector-n1-84-left16-unit-rows-independent-audit.json'

def main():
    original=json.loads(INPUT.read_text())
    left=json.loads(producer.LEFT.read_text())
    phases=json.loads(producer.PHASE.read_text())['abstract_spinor_phase_from_physical']
    triples={t:i for i,t in enumerate(combinations(range(9),3))}
    right=producer.wedge_records((0,1,2),triples)
    data=defaultdict(complex)
    for vectors,radical,c in left['highest_seed']:
        for physical,v in producer.wedge_records(vectors,triples).items():
            for right_physical,w in right.items():
                data[(physical,radical,right_physical)] += c*phases[radical]*v*w
    records=[[a,r,b,*adapter.gaussian(c)] for (a,r,b),c in sorted(data.items()) if c]
    assert len(records)==original['total_typed_records']
    rotor=raw.load_h(); _,join=split.read_join();pbw=pbw_api.load_pbw()
    inverse={state:index for index,state in enumerate(pbw[0])}
    rows=[]
    for index in (54817,27031):
        row=audit.selected_unit_input(records,index,rotor,join,pbw,inverse)
        old=next(c for c in original['columns'] if c['unit_input']==index)
        assert row['split_ket_support']==old['split_ket_support']
        assert row['unit_ket_support']==old['unit_ket_support']
        assert row['scale']==old['integer_scale']
        assert row['Fhat_support']==old['Fhat_support_real_imag']
        assert row['selected_rows']==old['selected_rows']
        rows.append(row)
    result={'schema':'p06-selector-n1-84-left16-unit-rows-independent-audit-v1',
            'passed':True,'input_sha256':hashlib.sha256(INPUT.read_bytes()).hexdigest(),
            'typed_records':len(records),'rows':rows,
            'scope':'Separate source tensor and C_F J^-1/U_phys replay on two selected unit inputs. Fhat primitive backend shared. Native C_sigma and selector not certified.'}
    OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(hashlib.sha256(OUT.read_bytes()).hexdigest(),len(records),[r['Fhat_support'] for r in rows])

if __name__=='__main__':main()
