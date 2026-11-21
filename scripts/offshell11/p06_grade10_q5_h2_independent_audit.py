#!/usr/bin/env python3
"""Independent all-mask cyclic and first-h2 split jets for three grade-ten hooks."""
from __future__ import annotations

from collections import defaultdict
from pathlib import Path
import hashlib
import itertools
import json
import struct

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
OUT=P06/'actual-image-curvature-fourform-grade10-q5-h2-independent-audit.json'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(path,magic):
    raw=path.read_bytes();assert raw[:8]==magic
    n,=struct.unpack_from('<I',raw,8)
    assert len(raw)==12+12*n
    d=dict(struct.unpack_from('<Iq',raw,12+12*i) for i in range(n))
    assert len(d)==n
    return d

def reverse32(x):return int(f'{x:032b}'[::-1],2)

def pair_filtered(formal,options):
    out=defaultdict(int)
    for mask,value in formal.items():
        old=[i for i in range(32) if mask>>i&1]
        assert len(old)==12
        rad=[];active=[]
        for i in old:
            a,b=options[i]
            if a[0]<16:rad.append(a);active.append(b)
            else:rad.append(b);active.append(a)
        for pair in itertools.combinations(range(12),2):
            indices=[rad[i][0] if i in pair else active[i][0] for i in range(12)]
            if len(set(indices))<12:continue
            sign=-1 if sum(indices[i]>indices[j] for i in range(12) for j in range(i+1,12))&1 else 1
            coefficient=value*sign
            for i in range(12):
                coefficient*=rad[i][1] if i in pair else active[i][1]
            out[sum(1<<i for i in indices)]+=coefficient
    return {m:v for m,v in out.items() if v}

def main():
    import sys
    sys.path.insert(0,str(ROOT/'scripts/offshell11'))
    from p06_psi_gamma_traceless_highest import source_step
    from p06_curvature_fourform_grade24_selector_weight_preflight import sign
    manifest_path=P06/'actual-image-curvature-fourform-grade10-q5-h2-filtered-jets.json'
    copies_path=P06/'actual-image-curvature-fourform-grade10-q5-theta20-30010-copies.json'
    high_path=P06/'actual-image-curvature-fourform-grade10-q5-theta20-40100-longitudinal.json'
    options_path=P06/'actual-image-curvature-fourform-grade14-q1-h8-inverse-rotor-options.bin'
    manifest,copies,high=[json.loads(p.read_text()) for p in (manifest_path,copies_path,high_path)]
    packed=struct.unpack('<128i',options_path.read_bytes())
    options=[((packed[4*i],packed[4*i+1]),(packed[4*i+2],packed[4*i+3])) for i in range(32)]
    report=[]
    paths=[manifest_path,copies_path,high_path,options_path]
    for entry in manifest['entries']:
        name=entry['name']
        if '30010' in name:
            copy=int(name[-1])
            source=next(x for x in copies['entries'] if x['copy']==copy)
            positive_path=ROOT/source['positive_D5']
            cyclic_path=ROOT/source['payload']
        else:
            positive_path=ROOT/high['positive_D5']
            cyclic_path=ROOT/high['payload']
        paths.extend((positive_path,cyclic_path))
        positive=read(positive_path,b'P06G10L1')
        cyclic=read(cyclic_path,b'P06PSGH1')
        assert len(positive)==len(cyclic)==entry['positive_D5_lowered_support']
        theta={}
        for mask,value in cyclic.items():
            original=reverse32(mask^0xffffffff)
            factor=-1 if (20*19//2)&1 else 1
            factor*=-1  # archived cyclic phase
            for i in range(32):
                if original>>i&1:factor*=sign(i)
            theta[original]=factor*value
        assert theta==positive
        assert all(not source_step(positive,r,True) for r in range(4))
        for root in (2,1,0):theta=source_step(theta,root,False)
        formal={}
        for mask,value in theta.items():
            factor=-1 if (20*19//2)&1 else 1
            for i in range(32):
                if mask>>i&1:factor*=sign(i)
            formal_mask=mask^0xffffffff
            bridge=-1 if (sum(i for i in range(32) if formal_mask>>i&1)+78)&1 else 1
            for i in range(32):
                if formal_mask>>i&1:bridge*=sign(i)
            formal[formal_mask]=factor*bridge*value
        formal_path=P06/f'actual-image-curvature-fourform-grade10-{name}-common-formal.bin'
        assert formal==read(formal_path,b'P06F14I1')
        paths.append(formal_path)
        numerator=pair_filtered(formal,options)
        assert all(v%2==0 for v in numerator.values())
        split={m:v//2 for m,v in numerator.items()}
        split_path=ROOT/entry['split_payload']
        assert split==read(split_path,b'P06H10J1')
        paths.append(split_path)
        assert len(split)==entry['split_h2_support']
        report.append({'name':name,'positive_D5_support':len(positive),
                       'formal_support':len(formal),'split_h2_support':len(split),
                       'cyclic_all_mask_equal':True,'formal_all_mask_equal':True,
                       'split_all_mask_equal':True,'first_split_cell':list(min(split.items()))})
        print(name,len(formal),len(split),flush=True)
    receipt={'schema':'p06-grade10-q5-h2-independent-audit-v1','passed':True,
             'entries':report,'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in paths},
             'scope':'All-mask cyclic inverse, D5 positive highest, common physical formal adapter and independent N2 pair-filtered inverse rotor with /2 input normalization for three q5 first-h2 hooks. Highest seed provenance and field Clebsch are bound to producer receipts; no Fhat target or correction inference.'}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT))

if __name__=='__main__':main()
