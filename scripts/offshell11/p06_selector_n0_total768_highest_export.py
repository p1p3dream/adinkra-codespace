#!/usr/bin/env python3
"""Exact two N0 Spin9 type768 highest sources and physical free records."""
from __future__ import annotations

import hashlib
import itertools
import json
import struct
from collections import defaultdict
from pathlib import Path

import numpy as np

import p06_grade24_h3_type768_highest_gate as spin
import p06_grade24_h3_type768_physical_source as physical
import p06_selector_n1_128_right128_total768_highest as linear
import p06_selector_n1_84_left16_right84_unit_rows as wedge

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'docs/11d-offshell-work/P06'
OUT=BASE/'actual-image-selector-n0-total768-highest-physical-sources.json'
TARGET=(3,3,3,1)

def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest()

def weight(triple,vector,spinor):
    return tuple(sum(spin.vw(v)[i] for v in triple)+spin.vw(vector)[i]+spin.sw(spinor)[i] for i in range(4))

def sign(items):
    return -1 if sum(items[i]>items[j] for i in range(len(items)) for j in range(i+1,len(items)))&1 else 1

def solve(kind, phases, gamma):
    triples=list(itertools.combinations(range(9),3))
    columns=[(t,v,a) for t in triples for v in range(9) for a in range(16) if weight(t,v,a)==TARGET]
    rows=defaultdict(dict)
    for col,(triple,v,a) in enumerate(columns):
        for root in range(4):
            for slot,x in enumerate(triple):
                moved=spin.vector_raise(x,root)
                if moved is None: continue
                changed=list(triple);changed[slot]=moved[0]
                if len(set(changed))==3:
                    linear.add(rows,('raise',root,tuple(sorted(changed)),v,a),col,moved[1]*sign(changed))
            moved=spin.vector_raise(v,root)
            if moved is not None: linear.add(rows,('raise',root,triple,moved[0],a),col,moved[1])
            moved=spin.spin_raise(a,root)
            if moved is not None: linear.add(rows,('raise',root,triple,v,moved),col,1)
        for output in range(16):
            coeff=gamma[spin.PHYSICAL_GAMMA_INDEX[v]][output][a]*phases[a]*phases[output]
            linear.add(rows,('trace',triple,output),col,coeff)
    rank,kernel=linear.exact_kernel(rows,len(columns))
    assert len(kernel)==1 and rank==len(columns)-1
    seed=[(columns[i],x) for i,x in enumerate(kernel[0]) if x]
    for row in rows.values(): assert sum(kernel[0][i]*x for i,x in row.items())==0
    return columns,rows,rank,seed

def main():
    phase_path=BASE/'actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    phases=json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    gamma=spin.read_gamma()
    rflat=np.array(struct.unpack_from('<2048q',physical.JOIN.read_bytes(),8+168),dtype=np.int64).reshape(32,32,2)
    inverse=rflat[:,:,0]+1j*rflat[:,:,1]
    gflat=np.array(struct.unpack_from('<11264b',physical.PHYS.read_bytes(),16392),dtype=np.int64).reshape(11,32,32)
    hp=gflat[2:11,16:,16:]
    reps=np.array(struct.unpack_from('<149248i',physical.REPS.read_bytes(),2120),dtype=np.int64).reshape(583,256)
    reconstruction=np.array([reps[231+(j+2)*32+(alpha+16),128:256]
                             for j in range(9) for alpha in range(16)],dtype=np.int64)
    assert np.array_equal(reconstruction[:128],np.eye(128,dtype=np.int64))
    triples={t:i for i,t in enumerate(itertools.combinations(range(9),3))}
    results=[]
    for kind in ('84x128','128x84'):
        columns,rows,rank,seed=solve(kind,phases,gamma)
        typed=defaultdict(complex)
        for (triple,v,a),coeff in seed:
            w=wedge.wedge_records(triple,triples)
            for j,numerator in physical.vector_numerators(v):
                for alpha in range(16):
                    z=inverse[16+alpha,a]
                    if not z: continue
                    for k,b in w.items():
                        scalar=coeff*phases[a]*numerator*z*b
                        if kind=='84x128': typed[(k,128+j*16+alpha)]+=scalar
                        else: typed[(128+j*16+alpha,k)]+=scalar
        records=[[l,r,*physical.gaussian(x)] for (l,r),x in sorted(typed.items())
                 if x and l<256 and r<256]
        assert records
        trace_checks=0
        for form in range(44,128):
            full=np.array([typed.get((form,128+j*16+alpha),0)
                           if kind=='84x128' else typed.get((128+j*16+alpha,form),0)
                           for j in range(9) for alpha in range(16)],dtype=complex)
            assert np.array_equal(reconstruction@full[:128].real,full.real)
            assert np.array_equal(reconstruction@full[:128].imag,full.imag)
            for out in range(16):
                value=sum(hp[j,out,alpha]*typed.get((form,128+j*16+alpha),0)
                          if kind=='84x128' else
                          hp[j,out,alpha]*typed.get((128+j*16+alpha,form),0)
                          for j in range(9) for alpha in range(16))
                assert value==0
                trace_checks+=1
        results.append({'sector':kind,'weight_columns':len(columns),'raising_trace_rows':len(rows),
                        'rank':rank,'highest_support':len(seed),
                        'highest_seed':[[list(t),v,a,c] for (t,v,a),c in seed],
                        'typed_free_records':records,'typed_record_count':len(records),
                        'physical_gamma_trace_checks':trace_checks})
    receipt={'schema':'p06-selector-n0-total768-highest-physical-v1','passed':True,
             'target_doubled_highest':list(TARGET),'entries':results,
             'scope':'Two abstract N0 type768 highest lines and typed physical free-coordinate records. They are ambient source lines only; right Morita contraction, U_phys, Fhat, C_sigma and selector remain open.',
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (phase_path,spin.GAMMA,physical.PHYS,physical.JOIN,physical.REPS)}}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),[(e['sector'],e['weight_columns'],e['rank'],e['highest_support'],e['typed_record_count']) for e in results])

if __name__=='__main__':main()
