#!/usr/bin/env python3
"""Independent exact replay of the two N0 highest and physical128 records."""
import hashlib
import itertools
import json
import struct
from collections import defaultdict
from pathlib import Path

import numpy as np

import p06_grade24_h3_type768_highest_gate as spin
import p06_grade24_h3_type768_physical_source as physical

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'docs/11d-offshell-work/P06'
SOURCE=BASE/'actual-image-selector-n0-total768-highest-physical-sources.json'
OUT=BASE/'actual-image-selector-n0-highest-physical-independent-audit.json'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def inversion(x):return -1 if sum(x[i]>x[j] for i in range(len(x)) for j in range(i+1,len(x)))%2 else 1

def main():
    src=json.loads(SOURCE.read_text());phase=json.loads((BASE/'actual-image-curvature-fourform-grade24-h3-type768-highest.json').read_text())['abstract_spinor_phase_from_physical']
    gamma=spin.read_gamma()
    invflat=np.array(struct.unpack_from('<2048q',physical.JOIN.read_bytes(),176),dtype=np.int64).reshape(32,32,2)
    inverse=invflat[:,:,0]+1j*invflat[:,:,1]
    gflat=np.array(struct.unpack_from('<11264b',physical.PHYS.read_bytes(),16392),dtype=np.int64).reshape(11,32,32)
    hp=gflat[2:11,16:,16:]
    reps=np.array(struct.unpack_from('<149248i',physical.REPS.read_bytes(),2120),dtype=np.int64).reshape(583,256)
    reconstruct=np.array([reps[231+(j+2)*32+(alpha+16),128:256] for j in range(9) for alpha in range(16)])
    assert np.array_equal(reconstruct[:128],np.eye(128,dtype=np.int64))
    triple_index={t:i for i,t in enumerate(itertools.combinations(range(9),3))}
    summaries=[]
    for item in src['entries']:
        seed=[(tuple(t),v,a,c) for t,v,a,c in item['highest_seed']]
        assert len(seed)==11 and item['weight_columns']==11 and item['rank']==10
        for root in range(4):
            raised=defaultdict(int)
            for t,v,a,c in seed:
                for slot,x in enumerate(t):
                    move=spin.vector_raise(x,root)
                    if move is not None:
                        changed=list(t);changed[slot]=move[0]
                        if len(set(changed))==3:raised[(tuple(sorted(changed)),v,a)]+=c*move[1]*inversion(changed)
                move=spin.vector_raise(v,root)
                if move is not None:raised[(t,move[0],a)]+=c*move[1]
                move=spin.spin_raise(a,root)
                if move is not None:raised[(t,v,move)]+=c
            assert not any(raised.values())
        abstract_trace=defaultdict(int)
        for t,v,a,c in seed:
            for out in range(16):
                abstract_trace[(t,out)]+=c*gamma[spin.PHYSICAL_GAMMA_INDEX[v]][out][a]*phase[a]*phase[out]
        assert not any(abstract_trace.values())
        full=defaultdict(complex)
        for t,v,a,c in seed:
            wedge=defaultdict(complex)
            for choices in itertools.product(*(physical.vector_numerators(x) for x in t)):
                axes=[j for j,_ in choices]
                if len(set(axes))<3:continue
                coeff=inversion(axes)
                for _,z in choices:coeff*=z
                wedge[44+triple_index[tuple(sorted(axes))]]+=coeff
            for form,wc in wedge.items():
                for j,vc in physical.vector_numerators(v):
                    for alpha in range(16):
                        value=c*phase[a]*wc*vc*inverse[16+alpha,a]
                        if item['sector']=='84x128':full[(form,128+j*16+alpha)]+=value
                        else:full[(128+j*16+alpha,form)]+=value
        full={key:value for key,value in full.items() if value}
        free={key:value for key,value in full.items() if max(key)<256}
        assert len(free)==len(item['typed_free_records'])==272
        expected={(l,r):complex(re,im) for l,r,re,im in item['typed_free_records']}
        assert free==expected
        for form in range(44,128):
            vector=np.array([full.get((form,128+j*16+a),0) if item['sector']=='84x128'
                             else full.get((128+j*16+a,form),0)
                             for j in range(9) for a in range(16)],dtype=complex)
            assert np.array_equal(reconstruct@vector[:128].real,vector.real)
            assert np.array_equal(reconstruct@vector[:128].imag,vector.imag)
            for out in range(16):
                assert sum(hp[j,out,a]*vector[j*16+a] for j in range(9) for a in range(16))==0
        summaries.append({'sector':item['sector'],'highest_support':len(seed),
                          'full_support':len(full),'free_records':len(free),
                          'Spin9_raising_checks':4,'physical_trace_checks':84*16,
                          'physical_reconstruction_checks':84*2})
    receipt={'schema':'p06-selector-n0-highest-physical-independent-audit-v1','passed':True,
             'entries':summaries,
             'scope':'Independent replay of both N0 total768 highest seeds, exact raising/gamma trace, vector/spinor phase adapter, 144-by-128 representative reconstruction and free-coordinate record equality. No selector inference.',
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (SOURCE,physical.JOIN,physical.PHYS,physical.REPS)}}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),summaries)

if __name__=='__main__':main()
