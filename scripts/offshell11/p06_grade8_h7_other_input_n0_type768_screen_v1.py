#!/usr/bin/env python3
"""Exact N0 type768 screen for one nonzero-input grade-eight h7 row."""
import argparse
import hashlib
import itertools
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path
import numpy as np
import p06_grade24_h3_type768_highest_gate as spin
import p06_grade24_h3_type768_physical_source as physical
import p06_selector_n1_128_live_total768_unit_rows as inverse_api
import p06_selector_split_to_unit_fock_adapter as rotor_api
import p06_selector_split_to_unit_physical_adapter_audit as adapter
import vector_grade14_transverse_scalar_coordinate_charge_dual as join_api
from p06_grade8_h1_n0_type768_literal_independent_v1 import physical_records
ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'docs/11d-offshell-work/P06'
MODULE=BASE/'actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-n0-type768-target-weight-module-v2.json'
PHASE=BASE/'actual-image-curvature-fourform-grade24-h3-type768-highest.json'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--input-state',type=int,required=True)
    parser.add_argument('--output',type=int,required=True)
    args=parser.parse_args()
    input_state=args.input_state
    output=args.output
    out=BASE/f'actual-image-curvature-fourform-grade8-h7-row{input_state}-{output}-n0-type768-screen-v1.json'
    assert not out.exists()
    module=json.loads(MODULE.read_text()); phase_data=json.loads(PHASE.read_text())
    assert module['passed'] and module['dimension_per_sector']==768
    assert module['target_weight']==[-1,-1,-1,1]
    output_weight=tuple(sum(spin.sw(i)[j] for i in range(16) if output>>i&1) for j in range(4))
    input_weight=tuple(sum(spin.sw(i)[j] for i in range(16) if input_state>>i&1) for j in range(4))
    assert tuple(output_weight[i]-input_weight[i] for i in range(4))==(1,1,1,-1)
    phase=phase_data['abstract_spinor_phase_from_physical']
    joined=np.frombuffer(physical.JOIN.read_bytes(),dtype='<i8',count=2048,offset=176).reshape(32,32,2)
    spin_inverse=joined[:,:,0]+1j*joined[:,:,1]
    triples={t:i for i,t in enumerate(itertools.combinations(range(9),3))}
    rotor=rotor_api.load_h()
    input_inverse=inverse_api.inverse_phys(input_state,rotor)
    assert input_inverse
    _,join=join_api.read_join()
    output_basis={label:660*value for label in rotor_api.candidate_split_labels(output)
                  if (value:=adapter.physical_basis(*label,rotor).get(output,0))}
    left_by_radical=defaultdict(dict)
    for (active,radical),value in output_basis.items():
        for left in range(44,256):
            z=join[left].get(active)
            if not z:continue
            old=left_by_radical[radical].get(left,(0,0))
            left_by_radical[radical][left]=(old[0]+value*z[0],old[1]+value*z[1])
    raw_columns={}
    for (active,radical),weight in input_inverse.items():
        for left,L in left_by_radical.get(radical,{}).items():
            for right in range(44,256):
                if not ((44<=left<128<=right<256) or (44<=right<128<=left<256)):continue
                R=join[right].get(active^255)
                if not R:continue
                sign=-1 if (active&0xaa).bit_count()&1 else 1
                re=L[0]*R[0]-L[1]*R[1]
                im=L[0]*R[1]+L[1]*R[0]
                old=raw_columns.get((left,right),(Fraction(0),Fraction(0)))
                raw_columns[left,right]=(old[0]+weight*sign*re,old[1]+weight*sign*im)
    raw_columns={k:v for k,v in raw_columns.items() if v!=(0,0)}
    entries=[];mutation=None
    for sector in ('84x128','128x84'):
        for state_index,state in enumerate(module['target_weight_states']):
            records=physical_records(state,sector,phase,spin_inverse,triples)
            real=imag=Fraction(0)
            for pair,(re,im) in records.items():
                x,y=raw_columns.get(pair,(0,0))
                real+=re*x-im*y;imag+=re*y+im*x
                if mutation is None and (re*x-im*y or re*y+im*x):
                    mutation={'sector':sector,'state_index':state_index,'physical_pair':list(pair),'one_record_delta':[str(re*x-im*y),str(re*y+im*x)]}
            entries.append({'sector':sector,'state_index':state_index,'real':str(real),'imag':str(imag),'record_count':len(records)})
    all_zero=all(e['real']==e['imag']=='0' for e in entries)
    receipt={'schema':'p06-grade8-h7-other-input-n0-type768-screen-v1','passed':True,
             'literal_row':[input_state,output],'N0_relevant_type768_zero':all_zero,
             'N0_input_inverse_support':len(input_inverse),
             'N0_raw_physical_nonzero_columns':len(raw_columns),
             'N0_type768_complex_columns_checked':len(entries),
             'entries':entries,'one_record_mutation_canary':mutation,
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (MODULE,PHASE,physical.JOIN,join_api.JOIN,Path(__file__))},
             'scope':'Complete relevant type768 N0 screen on one nonzero-input literal h7 row. N2, N4, N6 and full selector remain separate.'}
    out.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(out),all_zero,len(raw_columns),len(entries))
if __name__=='__main__':main()
