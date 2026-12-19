#!/usr/bin/env python3
"""Separate physical84 source assembly and all-dual native constraint replay."""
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
INPUT=BASE/'actual-image-selector-n1-84-left16-native-source-membership.json'
SEED=BASE/'actual-image-curvature-fourform-selector-n1-left16-probe.json'
PHASE=BASE/'actual-image-curvature-fourform-grade24-h3-type768-highest.json'
OUT=BASE/'actual-image-selector-n1-84-left16-native-source-independent-audit.json'

def gaussian(z):
    assert z.real==int(z.real) and z.imag==int(z.imag)
    return int(z.real),int(z.imag)

def main():
    saved=json.loads(INPUT.read_text())
    seed=json.loads(SEED.read_text())
    phase=json.loads(PHASE.read_text())['abstract_spinor_phase_from_physical']
    triples={triple:i for i,triple in enumerate(itertools.combinations(range(9),3))}
    physical=defaultdict(complex)
    for vectors,r,c in seed['highest_seed']:
        for choices in itertools.product(*(adapter.vector_numerators(v) for v in vectors)):
            axes=[a for a,_ in choices]
            if len(set(axes))<3:continue
            inversions=sum(axes[i]>axes[j] for i in range(3) for j in range(i+1,3))
            scalar=c*phase[r]*(-1 if inversions&1 else 1)
            for _,v in choices:scalar*=v
            physical[(44+triples[tuple(sorted(axes))],r)]+=scalar
    physical={k:gaussian(v) for k,v in physical.items() if v}
    assert len(physical)==saved['typed_source_records']==84
    _,inv=split.read_join()
    terms=nrow.b8_integer_terms();charge=split.charge_dual()
    max_source=max_q3=0
    for dual in range(256):
        source=defaultdict(lambda:[0,0])
        for (left,r),(x,y) in physical.items():
            step,out_r=split.prime_act(r,dual)
            if not step:continue
            for a,(u,v) in inv[left].items():
                cell=source[(a<<8)|out_r]
                cell[0]+=step*(x*u-y*v)
                cell[1]+=step*(x*v+y*u)
        source={k:tuple(v) for k,v in source.items() if v!=(0,0) and v!=[0,0]}
        q8=mrow.project(source,8)
        q3=mrow.project(source,3)
        n=nrow.subtract_scaled(nrow.b8_apply_int(q3,terms,charge),q3,15360) if q3 else {}
        assert not q8 and not n,dual
        max_source=max(max_source,len(source));max_q3=max(max_q3,len(q3))
    assert max_source==saved['maximum_source_support']
    assert max_q3==saved['maximum_q3_support']
    result={'schema':'p06-selector-n1-84-left16-native-source-independent-audit-v1',
            'passed':True,'producer_sha256':hashlib.sha256(INPUT.read_bytes()).hexdigest(),
            'typed_source_records':len(physical),'dual_columns_checked':256,
            'M_q8_and_N_old_zero_all_columns':True,
            'maximum_source_support':max_source,'maximum_q3_support':max_q3,
            'evaluation_frame':'normalized nonnull p=z',
            'valid_null_DVR_leading_source_inference':False,
            'scope':'Independent physical84 wedge/phase source assembly and all256 native split M/N replay at normalized nonnull p=z. Constraint kernels use the same archived exact backends. This does not identify the regular null-DVR leading source lattice; U_phys Fhat and selector remain separate.'}
    OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(hashlib.sha256(OUT.read_bytes()).hexdigest(),len(physical),max_source,max_q3)

if __name__=='__main__':main()
