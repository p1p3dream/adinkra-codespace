#!/usr/bin/env python3
"""Independent physical typing and selected Morita column for eight 84 sources."""
import hashlib
import itertools
import json
import struct
import sys
from collections import defaultdict
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'scripts/offshell11'))
import p06_grade24_h3_type768_physical_source as physical
import p06_selector_n1_128_live_unit_rows_independent_audit as operator
import p06_selector_split_to_unit_fock_adapter as raw
import vector_grade14_transverse_scalar_coordinate_charge_dual as split
import p06_grade24_h3_f1_probe as pbw_api

BASE=ROOT/'docs/11d-offshell-work/P06'
HIGHEST=BASE/'actual-image-selector-n1-84-all10-total768-highest.json'
PRODUCER=BASE/'actual-image-selector-n1-84-all10-target-row.json'
PHASE=BASE/'actual-image-curvature-fourform-grade24-h3-type768-highest.json'
OUT=BASE/'actual-image-selector-n1-84-all10-row-independent-audit.json'

def triple(vectors,index):
    out=defaultdict(complex)
    for terms in itertools.product(*(physical.vector_numerators(v) for v in vectors)):
        axes=[a for a,_ in terms]
        if len(set(axes))<3:continue
        sign=-1 if sum(axes[i]>axes[j] for i in range(3) for j in range(i+1,3))&1 else 1
        z=sign
        for _,v in terms:z*=v
        out[44+index[tuple(sorted(axes))]]+=z
    return {k:v for k,v in out.items() if v}

def pair(vectors,index):
    full=defaultdict(complex)
    for (j,x),(k,y) in itertools.product(physical.vector_numerators(vectors[0]),
                                         physical.vector_numerators(vectors[1])):
        full[(j,k)]+=x*y
        full[(k,j)]+=x*y
    return full,{index[(j,k)]:v for (j,k),v in full.items() if (j,k) in index and v}

def main():
    saved=json.loads(PRODUCER.read_text());highest=json.loads(HIGHEST.read_text())
    phases=json.loads(PHASE.read_text())['abstract_spinor_phase_from_physical']
    triples={t:i for i,t in enumerate(itertools.combinations(range(9),3))}
    reps=np.array(struct.unpack_from('<149248i',physical.REPS.read_bytes(),2120),dtype=np.int64).reshape(583,256)
    pairs={}
    eleven_pairs=list(itertools.combinations_with_replacement(range(11),2))
    for j,k in list(itertools.combinations_with_replacement(range(9),2))[:-1]:
        row=reps[eleven_pairs.index((j+2,k+2)),:44]
        nz=np.flatnonzero(row)
        assert len(nz)==1 and row[nz[0]]==1
        pairs[(j,k)]=int(nz[0])
    assert set(pairs.values())==set(range(44))
    rotor=raw.load_h();_,join=split.read_join();pbw=pbw_api.load_pbw();inverse={v:i for i,v in enumerate(pbw[0])}
    entries=[]
    for item in highest['entries']:
        kind=item['right_type']
        for seed_index,seed in enumerate(item['highest_seeds']):
            records=defaultdict(complex)
            trace=defaultdict(complex)
            for term in seed:
                left=triple(term['left_threeform'],triples)
                if kind=='84':right=triple(term['right_vectors'],triples)
                else:
                    full,right=pair(term['right_vectors'],pairs)
                    for (j,k),value in full.items():
                        if j==k:trace[term['radical_spinor']]+=term['coefficient']*value
                scale=term['coefficient']*phases[term['radical_spinor']]
                for l,x in left.items():
                    for r,y in right.items():records[(l,term['radical_spinor'],r)]+=scale*x*y
            if kind=='44':assert not any(trace.values())
            typed=[]
            for (l,rad,r),value in sorted(records.items()):
                if not value:continue
                assert value.real==int(value.real) and value.imag==int(value.imag)
                typed.append([l,rad,r,int(value.real),int(value.imag)])
            row=operator.selected_unit_input(typed,54817,rotor,join,pbw,inverse,
                                             morita_parity=1)
            original=next(e for e in saved['entries'] if e['right_type']==kind and e['seed_index']==seed_index)
            assert len(typed)==original['typed_records']
            assert row['split_ket_support']==original['split_ket_support']==0
            assert row['unit_ket_support']==0 and row['Fhat_support']==[0,0]
            entries.append({'right_type':kind,'seed_index':seed_index,
                            'typed_records':len(typed),'split_ket_support':0,
                            'right44_trace_zero':kind!='44' or not any(trace.values())})
    assert len(entries)==8
    receipt={'schema':'p06-selector-n1-84-all10-row-independent-audit-v1',
             'passed':True,'producer_sha256':hashlib.sha256(PRODUCER.read_bytes()).hexdigest(),
             'highest_sha256':hashlib.sha256(HIGHEST.read_bytes()).hexdigest(),
             'unit_input_output':[54817,26898],'all_eight_split_kets_zero':True,
             'entries':entries,
             'scope':'Independent vector numerator, exterior/right44 trace, C_F J^-1 and U_phys assembly on one unit input. Zero before Fhat. Does not prove null-DVR liftability or selector exclusion.'}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(hashlib.sha256(OUT.read_bytes()).hexdigest(),len(entries))

if __name__=='__main__':main()
