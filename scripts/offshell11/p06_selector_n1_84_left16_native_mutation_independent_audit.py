#!/usr/bin/env python3
"""Independent one-record N_old mutation for the nonnull left16 source."""
import hashlib
import itertools
import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'scripts/offshell11'))
import p06_grade24_h3_type768_physical_source as adapter
import vector_grade14_transverse_scalar_coordinate_charge_dual as split
import vector_grade14_strict_source_m_row_exact as mrow
import vector_grade14_strict_source_n_row_exact as nrow

BASE=ROOT/'docs/11d-offshell-work/P06'
SOURCE=BASE/'actual-image-selector-n1-84-left16-native-source-independent-audit.json'
MUTATION=BASE/'actual-image-selector-n1-84-left16-native-mutation.json'
SEED=BASE/'actual-image-curvature-fourform-selector-n1-left16-probe.json'
PHASE=BASE/'actual-image-curvature-fourform-grade24-h3-type768-highest.json'
OUT=BASE/'actual-image-selector-n1-84-left16-native-mutation-independent-audit.json'

def main():
    seed=json.loads(SEED.read_text());phase=json.loads(PHASE.read_text())['abstract_spinor_phase_from_physical']
    triples={t:i for i,t in enumerate(itertools.combinations(range(9),3))}
    records=defaultdict(complex)
    for vectors,r,c in seed['highest_seed']:
        for choices in itertools.product(*(adapter.vector_numerators(v) for v in vectors)):
            axes=[a for a,_ in choices]
            if len(set(axes))<3:continue
            sign=-1 if sum(axes[i]>axes[j] for i in range(3) for j in range(i+1,3))&1 else 1
            value=c*phase[r]*sign
            for _,x in choices:value*=x
            records[(44+triples[tuple(sorted(axes))],r)]+=value
    records={k:v for k,v in records.items() if v}
    assert len(records)==84 and min(records)==(44,4)
    records[(44,4)]+=1
    _,inverse=split.read_join();source=defaultdict(lambda:[0,0])
    for (left,r),z in records.items():
        assert z.real==int(z.real) and z.imag==int(z.imag)
        step,out_r=split.prime_act(r,63)
        if not step:continue
        x,y=int(z.real),int(z.imag)
        for a,(u,v) in inverse[left].items():
            cell=source[(a<<8)|out_r]
            cell[0]+=step*(x*u-y*v);cell[1]+=step*(x*v+y*u)
    source={k:tuple(v) for k,v in source.items() if v!=[0,0]}
    q8=mrow.project(source,8);q3=mrow.project(source,3)
    n=nrow.subtract_scaled(nrow.b8_apply_int(q3,nrow.b8_integer_terms(),split.charge_dual()),q3,15360)
    first=[min(n),*n[min(n)]]
    saved=json.loads(MUTATION.read_text())
    assert not q8 and len(n)==196 and first==[1022,0,8357765839847424000]
    assert first==saved['first_N_old_cell']
    result={'schema':'p06-selector-n1-84-left16-native-mutation-independent-audit-v1',
            'passed':True,'source_sha256':hashlib.sha256(SOURCE.read_bytes()).hexdigest(),
            'producer_sha256':hashlib.sha256(MUTATION.read_bytes()).hexdigest(),
            'evaluation_frame':'normalized nonnull p=z',
            'mutated_record':[44,4,'+1'],'dual_column':63,
            'M_q8_support':len(q8),'N_old_support':len(n),'first_N_old_cell':first,
            'scope':'Independent one-record mutation sensitivity for the nonnull native split N_old screen. Not a null-DVR or selector test.'}
    OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(hashlib.sha256(OUT.read_bytes()).hexdigest())

if __name__=='__main__':main()
