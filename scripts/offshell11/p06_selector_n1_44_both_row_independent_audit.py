#!/usr/bin/env python3
"""Independent physical44 N1 two-line selected Morita column replay."""
import hashlib
import itertools
import json
import struct
import sys
from collections import defaultdict
from fractions import Fraction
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
HIGHEST=BASE/'actual-image-selector-n1-44-right84-total768-highest.json'
PRODUCER=BASE/'actual-image-selector-n1-44-both-target-row.json'
PHASE=BASE/'actual-image-curvature-fourform-grade24-h3-type768-highest.json'
OUT=BASE/'actual-image-selector-n1-44-both-row-independent-audit.json'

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

def main():
    saved=json.loads(PRODUCER.read_text());highest=json.loads(HIGHEST.read_text())
    phases=json.loads(PHASE.read_text())['abstract_spinor_phase_from_physical']
    triples={t:i for i,t in enumerate(itertools.combinations(range(9),3))}
    reps=np.array(struct.unpack_from('<149248i',physical.REPS.read_bytes(),2120),dtype=np.int64).reshape(583,256)
    pairs={};eleven=list(itertools.combinations_with_replacement(range(11),2))
    for j,k in list(itertools.combinations_with_replacement(range(9),2))[:-1]:
        row=reps[eleven.index((j+2,k+2)),:44]
        nz=np.flatnonzero(row)
        assert len(nz)==1 and row[nz[0]]==1
        pairs[(j,k)]=int(nz[0])
    rotor=raw.load_h();_,join=split.read_join();pbw=pbw_api.load_pbw();inverse={v:i for i,v in enumerate(pbw[0])}
    output=[]
    for seed_index,seed in enumerate(highest['highest_seeds']):
        full=defaultdict(complex)
        for term in seed:
            u,v=term['metric_pair'];rad=term['radical_spinor'];c=term['coefficient']*phases[rad]
            right=triple(term['right_threeform'],triples)
            for (j,x),(k,y) in itertools.product(physical.vector_numerators(u),physical.vector_numerators(v)):
                for right_index,z in right.items():
                    full[(j,k,rad,right_index)]+=c*x*y*z
                    full[(k,j,rad,right_index)]+=c*x*y*z
        traces=defaultdict(complex)
        for (j,k,rad,right),value in full.items():
            if j==k:traces[(rad,right)]+=value
        assert not any(traces.values())
        typed=[]
        for (j,k,rad,right),value in sorted(full.items()):
            if (j,k) not in pairs or not value:continue
            assert value.real==int(value.real) and value.imag==int(value.imag)
            typed.append([pairs[(j,k)],rad,right,int(value.real),int(value.imag)])
        full_records=sum(bool(value) for (j,k,_,_),value in full.items() if j<=k)
        assert full_records==saved['entries'][seed_index]['typed_records']
        selected=operator.selected_unit_input(typed,54817,rotor,join,pbw,inverse,morita_parity=1)
        assert selected['split_ket_support']==saved['entries'][seed_index]['split_ket_support']==0
        control=operator.selected_unit_input(typed,None,rotor,join,pbw,inverse,morita_parity=1,
                                             split_bra_override={(3,127):Fraction(1)})
        assert control['split_ket_support']==saved['entries'][seed_index]['control_split_ket_support']==1
        output.append({'seed_index':seed_index,'typed_free_records':len(typed),
                       'typed_full_symmetric_records':full_records,
                       'split_ket_support_on_unit54817':0,'positive_control_split_ket_support':1})
    result={'schema':'p06-selector-n1-44-both-row-independent-audit-v1','passed':True,
            'producer_sha256':hashlib.sha256(PRODUCER.read_bytes()).hexdigest(),
            'highest_sha256':hashlib.sha256(HIGHEST.read_bytes()).hexdigest(),
            'unit_input_output':[54817,26898],'entries':output,
            'scope':'Independent vector numeral, symmetric tracefree 44, exterior84, C_F J^-1 and U_phys replay on both saved highest lines. Both split kets vanish before Fhat, with nonzero controls. Null-DVR liftability and selector remain open.'}
    OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(hashlib.sha256(OUT.read_bytes()).hexdigest(),output)

if __name__=='__main__':main()
