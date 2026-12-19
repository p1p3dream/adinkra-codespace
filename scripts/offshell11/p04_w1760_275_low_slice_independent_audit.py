#!/usr/bin/env python3
"""Independent Lie typing and quotient-rank audit of the W1760 low slice."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

import p04_w1760_275_low_slice as producer
from p04_aux330_variance_canary import vector_action, spin_action
from p04_aux65_composition_screen import gamma_data

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031'
PRIMARY=BASE/'w1760_275_low_slice.json'
OUT=BASE/'w1760_275_low_slice_independent_audit.json'
G,_=gamma_data()


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def add(out,key,value):
    if value:
        out[key]+=value
        if not out[key]:del out[key]


def act_chi(chi,a,b):
    out=np.zeros_like(chi)
    for i,j,s in np.argwhere(chi):
        value=int(chi[i,j,s])
        for target,coefficient in vector_action(a,b,int(i),True):
            out[target,j,s]+=value*coefficient
        for target,coefficient in vector_action(a,b,int(j),True):
            out[i,target,s]+=value*coefficient
        target,coefficient=spin_action(G,a,b,int(s))
        out[i,j,target]+=value*coefficient
    return out


def act_hook(hook,a,b):
    out=defaultdict(int)
    for (i,j,k),value in hook.items():
        for target,coefficient in vector_action(a,b,i,True):
            add(out,(target,j,k),value*coefficient)
        for slot in (j,k):
            for target,coefficient in vector_action(a,b,slot,True):
                jj=target if slot==j else j
                kk=k if slot==j else target
                if jj==kk:continue
                sign=1
                if jj>kk:jj,kk=kk,jj;sign=-1
                add(out,(i,jj,kk),value*coefficient*sign)
    return dict(out)


def returned_covariance(chi,charge,a,b):
    left=act_hook(producer.return_hook(chi,charge),a,b)
    right=defaultdict(int)
    for key,value in producer.return_hook(act_chi(chi,a,b),charge).items():
        add(right,key,value)
    target,coefficient=spin_action(G,a,b,charge)
    for key,value in producer.return_hook(chi,target).items():
        add(right,key,coefficient*value)
    return left==dict(right)


def main():
    primary=json.loads(PRIMARY.read_text())
    assert primary['passed']
    cases=[('nonnull_transverse',{0:1},{(1,2):1}),
           ('null_transverse',{0:1,1:1},{(2,3):1}),
           ('null_mixed',{0:1,1:1},{(0,2):1,(1,2):-1})]
    results=[]
    samples=[]
    for name,p,h in cases:
        T=producer.tensor275(p,h)
        row=[]
        for kind in (0,1):
            chi=producer.source275(T,p,0,kind)
            # Integral projector P=13Π is idempotent up to scale13.
            assert np.array_equal(producer.project1760(chi),13*chi)
            returned=producer.return_hook(chi,0)
            row.append({'projected_W_nonzero_cells':int(np.count_nonzero(chi)),
                        'return_hook_nonzero_cells':len(returned)})
            if chi.any():samples.append((name,kind,chi))
        results.append({'case':name,'channels':row})
    assert [(r['case'],[(x['projected_W_nonzero_cells'],x['return_hook_nonzero_cells']) for x in r['channels']])
            for r in results]==[(r['case'],[(x['projected_W_nonzero_cells'],x['return_hook_nonzero_cells']) for x in r['channels']])
                               for r in primary['cases']]
    assert results[2]['channels'][0]['projected_W_nonzero_cells']==0
    assert results[2]['channels'][1]['projected_W_nonzero_cells']>0
    covariance_checks=0
    for name,kind,chi in samples:
        for a,b in itertools.combinations(range(11),2):
            assert returned_covariance(chi,0,a,b),(name,kind,a,b)
            covariance_checks+=1
    assert covariance_checks==len(samples)*55==4*55
    receipt={'schema':'p04-w1760-275-low-slice-independent-audit-v1','passed':True,
             'primary_sha256':sha(PRIMARY),
             'P1760_squared_equals_13P_cases':6,
             'all55_Lie_return_covariance_checks':covariance_checks,
             'case_source_return_support':results,
             'null_quotient_inference_valid':False,
             'scope':'Checks six projected source supports, P²=13P, and all55 Lorentz Lie generators on four nonzero W sources with dual symmetric slots and covariant hook return. The producer null quotient comparison used an e0 gauge basis, not the actual null K_A(p), so no null quotient incompatibility is inferred. A→W gauge descent, full Hom basis and Q closure are not certified.',
             'input_sha256':{str(PRIMARY.relative_to(ROOT)):sha(PRIMARY)}}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),covariance_checks)


if __name__=='__main__':main()
