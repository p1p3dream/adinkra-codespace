#!/usr/bin/env python3
"""Abstract tensor audit of the integral 1430 Young/trace projector."""

import hashlib
import itertools
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'results/direct_splitting_p04_aux_hook3_20261031/projector_independent_audit.json'
SOURCE=ROOT/'results/direct_splitting_p04_aux_hook3_20261031/projector_receipt.json'
AXES=range(11)
TRIPLES=list(itertools.combinations(AXES,3))
PAIRS=list(itertools.combinations(AXES,2))
QUADS=list(itertools.combinations(AXES,4))

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()

def exterior_delta(axes,ordered):
    if len(set(axes))!=len(axes) or tuple(sorted(axes))!=ordered:return 0
    return -1 if sum(axes[i]>axes[j] for i in range(len(axes)) for j in range(i+1,len(axes)))%2 else 1

def entry(i,J,v,K):
    out=27*(i==v)*exterior_delta(J,K)
    for r,j in enumerate(J):
        remaining=J[:r]+J[r+1:]
        out+=9*(-1)**r*(j==v)*exterior_delta((i,)+remaining,K)
        if i==j:out-=4*(-1)**r*exterior_delta((v,)+remaining,K)
    return out

def column(v,K):
    return {(i,J):z for i in AXES for J in TRIPLES if (z:=entry(i,J,v,K))}

def antisym_value(col,i,J):
    canon=tuple(sorted(J))
    if len(set(J))<3:return 0
    return exterior_delta(J,canon)*col.get((i,canon),0)

def main():
    source=json.loads(SOURCE.read_text())
    assert source['passed'] and source['rank']==3 and source['integral_scale']==36
    samples=[(0,(1,2,3)),(0,(0,1,2)),(6,(4,7,10)),(10,(0,5,9))]
    checks=[]
    for v,K in samples:
        h=column(v,K)
        assert h
        for Q in QUADS:
            assert sum((-1)**r*antisym_value(h,j,Q[:r]+Q[r+1:]) for r,j in enumerate(Q))==0
        for P in PAIRS:
            assert sum(antisym_value(h,i,(i,)+P) for i in AXES)==0
        h2={}
        for (i,J),c in h.items():
            for key,z in column(i,J).items():h2[key]=h2.get(key,0)+c*z
        h2={key:z for key,z in h2.items() if z}
        assert h2=={key:36*z for key,z in h.items()}
        checks.append({'input':[v,list(K)],'support':len(h),'max_abs':max(abs(z) for z in h.values()),'wedge_checks':len(QUADS),'trace_checks':len(PAIRS),'idempotence_scale':36})
    result={'schema':'p04-aux-hook3-abstract-projector-independent-v1','passed':True,
            'ambient_dimension':11*len(TRIPLES),'hook_dimension':1430,
            'checks':checks,'source_sha256':sha(SOURCE),
            'scope':'Independent abstract Euclideanized tensor check of Young alternation, tracefree condition, and H^2=36H on four basis inputs. Lorentz/Clifford typing of X and Y remains a separate gate.'}
    OUT.write_text(json.dumps(result,sort_keys=True,indent=2)+'\n')
    print(OUT,sha(OUT))

if __name__=='__main__':main()
