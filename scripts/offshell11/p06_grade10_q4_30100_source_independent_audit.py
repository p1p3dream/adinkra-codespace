#!/usr/bin/env python3
"""Independent two-copy theta18 30100 D5 and cyclic source replay."""
from __future__ import annotations

from collections import Counter,defaultdict
from pathlib import Path
import hashlib
import json
import math
import struct
import sys

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'scripts'))
P06=ROOT/'docs/11d-offshell-work/P06'
OUT=P06/'actual-image-curvature-fourform-grade10-q4-theta18-30100-source-independent-audit.json'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p,magic):
    raw=p.read_bytes();assert raw[:8]==magic
    n,=struct.unpack_from('<I',raw,8);assert len(raw)==12+12*n
    return dict(struct.unpack_from('<Iq',raw,12+12*i) for i in range(n))

def descend(seed,paths,coeffs,step):
    uses=Counter(tuple(path[:depth]) for path in paths for depth in range(1,len(path)+1))
    cache={():seed};result=defaultdict(int)
    for path,coef in zip(paths,coeffs):
        prefix=()
        for root in path:
            nxt=prefix+(root,)
            if nxt not in cache:cache[nxt]=step(cache[prefix],root,False)
            prefix=nxt
        if coef:
            for mask,value in cache[prefix].items():result[mask]+=coef*value
        for depth in range(len(path),0,-1):
            key=path[:depth];uses[key]-=1
            if uses[key]==0:cache.pop(key,None)
    return {m:v for m,v in result.items() if v}

def reverse32(x):return int(f'{x:032b}'[::-1],2)

def main():
    from generate_level18_direct_kernels import half_groups,highest,weight_basis
    from p06_psi_gamma_traceless_highest import source_step
    from p06_curvature_fourform_theta28_scalar_gate import sign
    from p06_grade18_q4_20010_longitudinal_export import field_step,field_pair
    prod_path=P06/'actual-image-curvature-fourform-grade10-q4-theta18-30100-copies.json'
    high_path=P06/'actual-image-curvature-fourform-grade10-q4-theta18-30100-highest-preflight.json'
    field_path=P06/'actual-image-curvature-fourform-grade14-q4-theta22-30100-source.json'
    field_audit=P06/'actual-image-curvature-fourform-grade14-high-hook-field-pairing-independent-audit.json'
    prod,hi,field,fa=[json.loads(p.read_text()) for p in
                      (prod_path,high_path,field_path,field_audit)]
    assert all(d['passed'] for d in (prod,hi,field,fa))
    paths=[tuple(p) for p in field['D5_paths']]
    coeffs=field['integer_path_coefficients']
    assert len(paths)==len(coeffs)==35
    field_seed={((0,0,0),(0,1,2)):1}
    field_image=descend(field_seed,paths,coeffs,field_step)
    physical=((5,5,5),(0,1,2))
    pairing,_=field_pair(field_image,physical)
    assert str(pairing)=='-9'
    basis=weight_basis(18,highest('30100'),half_groups(0),half_groups(16))
    assert len(basis)==12292
    reports=[];states=[]
    inputs=[prod_path,high_path,field_path,field_audit]
    for entry in prod['entries']:
        source_entry=next(x for x in hi['entries'] if x['copy']==entry['copy'])
        p=ROOT/source_entry['payload'];raw=p.read_bytes()
        assert raw[:8]==b'P06G10H1'
        count,width=struct.unpack_from('<II',raw,8)
        assert count==len(basis) and width in (2,4)
        vals=struct.unpack_from('<'+('h' if width==2 else 'i')*count,raw,16)
        seed={m:v for m,v in zip(basis,vals) if v}
        assert len(seed)==source_entry['support']
        assert all(not source_step(seed,r,True) for r in range(5))
        positive=descend(seed,paths,coeffs,source_step)
        divisor=math.gcd(*positive.values())
        positive={m:v//divisor for m,v in positive.items()}
        pp=ROOT/entry['positive_D5'];assert positive==read(pp,b'P06G10L1')
        cp=ROOT/entry['payload'];cyclic=read(cp,b'P06PSGH1')
        reconstructed={}
        for mask,value in cyclic.items():
            old=reverse32(mask^0xffffffff)
            factor=-1 if (18*17//2)&1 else 1
            factor*=-1
            for i in range(32):
                if old>>i&1:factor*=sign(i)
            reconstructed[old]=factor*value
        assert reconstructed==positive
        states.append(positive);inputs.extend((p,pp,cp))
        reports.append({'copy':entry['copy'],'highest_support':len(seed),
                        'positive_support':len(positive),'positive_gcd':divisor,
                        'cyclic_support':len(cyclic),'all_masks_equal':True})
        print(entry['copy'],len(positive),flush=True)
    a,b=states;m0,m1=prod['independence_witness']['masks']
    det=a.get(m0,0)*b.get(m1,0)-a.get(m1,0)*b.get(m0,0)
    assert det==9600
    receipt={'schema':'p06-grade10-q4-theta18-30100-source-independent-audit-v1',
             'passed':True,'field_pairing':str(pairing),'D5_paths':35,
             'entries':reports,'two_copy_minor':det,
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in inputs},
             'scope':'Independent highest seed, 35-path D5, E3 field pairing and all-mask cyclic replay for two primitive grade10 q4 30100 sources. Common null jets, C_sigma and selector remain open.'}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),det)

if __name__=='__main__':main()
