#!/usr/bin/env python3
"""Independent exact four-source grade-ten height-two target audit."""
from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
from pathlib import Path
import hashlib
import itertools
import json

import numpy as np

import p06_grade10_q5_h2_independent_audit as source_audit
import p06_grade10_h0_independent_audit as fock_audit
import p06_grade24_h3_f1_probe as pbw_api

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
OUT=P06/'actual-image-curvature-fourform-grade10-h2-four-source-independent-audit.json'
ROWS=((54817,26898),(6169,5739),(46241,27058),(32389,28566))

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def allowed_masks(source,target,degree):
    diff=source^target
    n=diff.bit_count()
    if n>degree or (degree-n)&1:return
    base=0;equal=[]
    for i in range(16):
        if diff>>i&1:base|=1<<(i if source>>i&1 else 31-i)
        else:equal.append(i)
    for pair in itertools.combinations(equal,(degree-n)//2):
        mask=base
        for i in pair:mask|=(1<<i)|(1<<(31-i))
        yield mask

def transpose_rotor(formal,options,degree,radical):
    out=defaultdict(int)
    for mask,value in formal.items():
        old=[i for i in range(32) if mask>>i&1]
        assert len(old)==degree
        rad=[];active=[]
        for i in old:
            a,b=options[i]
            if a[0]<16:rad.append(a);active.append(b)
            else:rad.append(b);active.append(a)
        for choice in itertools.combinations(range(degree),radical):
            selected=set(choice)
            indices=[rad[i][0] if i in selected else active[i][0] for i in range(degree)]
            if len(set(indices))<degree:continue
            sign=-1 if sum(indices[i]>indices[j] for i in range(degree)
                              for j in range(i+1,degree))&1 else 1
            c=value*sign
            for i in range(degree):c*=rad[i][1] if i in selected else active[i][1]
            out[sum(1<<i for i in indices)]+=c
    return {m:v for m,v in out.items() if v}

def determinant(rows):
    m=[[Fraction(x) for x in row] for row in rows]
    det=Fraction(1)
    for i in range(len(m)):
        p=next(j for j in range(i,len(m)) if m[j][i])
        if p!=i:m[i],m[p]=m[p],m[i];det=-det
        v=m[i][i];det*=v
        for j in range(i+1,len(m)):
            t=m[j][i]/v
            m[j]=[a-t*b for a,b in zip(m[j],m[i])]
    assert det.denominator==1
    return det.numerator

def main():
    target_path=P06/'actual-image-curvature-fourform-grade10-h2-complete-four-source-dual-target.json'
    producer_path=P06/'actual-image-curvature-fourform-grade10-h2-complete-four-source-necessary-gate-v2.json'
    height_path=P06/'actual-image-curvature-fourform-grade10-h0-h2-exact-height-correction-independent-audit.json'
    jets_path=P06/'actual-image-curvature-fourform-grade10-q5-h2-filtered-jets.json'
    old_path=P06/'actual-image-curvature-fourform-grade14-first-hook-common-jets.json'
    source_paths=[P06/'actual-image-curvature-fourform-grade10-q5-h2-independent-audit.json',
                  P06/'actual-image-curvature-fourform-grade10-q5-theta20-30010-source-independent-audit.json',
                  P06/'actual-image-curvature-fourform-grade10-q5-theta20-40100-source-independent-audit.json']
    n1_paths=[P06/'actual-image-selector-grade18-h4-n1-weight-row-shortcut.json',
              P06/'actual-image-selector-grade14-h2-n1-weight-row-independent-audit.json']
    paths=[target_path,producer_path,height_path,jets_path,old_path,*source_paths,*n1_paths]
    target,producer,height,jets,old,*rest=[json.loads(p.read_text()) for p in paths]
    assert all(x['passed'] for x in (target,producer,height,jets,old,*rest))
    assert height['actual_h2_multiplicity']==4
    gamma_path=ROOT/'results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin'
    gamma=np.frombuffer(gamma_path.read_bytes(),dtype='<i2',count=11*32*32,offset=72).astype(np.int64).reshape(11,32,32)
    transpose=(np.eye(32,dtype=np.int64)+gamma[0]@(gamma[1]+gamma[6])).T
    options=[tuple((i,int(transpose[i,j])) for i in range(32) if transpose[i,j]) for j in range(32)]
    assert all(len(x)==2 for x in options)
    states,starts,sizes,offsets,matrix=pbw_api.load_pbw()
    reverse={out:[] for _,out in ROWS}
    for idx,state in enumerate(states):
        for j in range(sizes[idx]):
            oi=starts[idx]+j;out=states[oi]
            if out not in reverse:continue
            raw=matrix[offsets[idx]+j]
            assert raw%256==0
            factor=raw//256+(660 if oi==idx else 0)
            if factor:reverse[out].append((state,factor))
    split={}
    for entry in jets['entries']:
        p=ROOT/entry['split_payload'];split[entry['name']]=source_audit.read(p,b'P06H10J1');paths.append(p)
    old_entry=old['entries'][0]
    assert old_entry['name']=='q5-theta24-30010'
    block=next(x for x in old_entry['blocks'] if x['height']==0)
    assert block['N']==0 and len(old_entry['blocks'])==5
    p=ROOT/block['payload'];paths.append(p)
    split['q7-theta24-30010-s1']=source_audit.read(p,b'P06H14J1')
    assert len(split['q7-theta24-30010-s1'])==70
    names=target['source_names'];assert list(split)==names
    rows=[];details=[]
    for inp,out in ROWS:
        right=defaultdict(int)
        for gen,sign in ((0,1),(16,-1)):
            coef,state=fock_audit.generator_action(gen,inp)
            if coef:right[state]+=sign*coef
        vals=[];stats={}
        for degree,radical,subset in ((12,2,names[:3]),(8,0,names[3:])):
            functional=defaultdict(int)
            for state,right_factor in right.items():
                for middle,fhat_factor in reverse[out]:
                    for mask in allowed_masks(state,middle,degree):
                        value=fock_audit.action(state,[fock_audit.term_prepare(mask,1)]).get(middle,0)
                        if value:functional[mask]+=right_factor*fhat_factor*value
            functional={m:v for m,v in functional.items() if v}
            dual=transpose_rotor(functional,options,degree,radical)
            stats[f'd{degree}n{radical}']=[len(functional),len(dual)]
            scale=1<<(degree//2)
            for name in subset:
                numerator=sum(split[name].get(mask,0)*coef for mask,coef in dual.items())
                assert numerator%scale==0
                vals.append(numerator//scale)
        expected=next(x for x in target['rows'] if (x['input'],x['output'])==(inp,out))
        assert vals==[expected['source_values'][name] for name in names]
        rows.append(vals);details.append({'input':inp,'output':out,'values':vals,'functional_support':stats})
        print(inp,out,vals,flush=True)
    det=determinant(rows)
    assert det==producer['raw_target_determinant']==2247444237975552000000000000
    first,other=rest[-2:]
    a=[e for e in first['entries'] if e.get('unit_input')==54817 and e.get('unit_output')==26898 and 'sector' in e]
    assert [e['target_weight_columns_scanned_until_first_hit'] for e in a]==[24,63,63,135,351]
    assert all(e['first_nonzero_raw_weight_basis'] is None for e in a)
    for inp,out in ROWS[1:]:
        r=next(e for e in other['rows'] if (e['input'],e['output'])==(inp,out))
        assert r['raw_weight_counts']==[24,63,63,135,351] and any(r['positive_control'])
    paths.extend((gamma_path,pbw_api.PBW))
    receipt={'schema':'p06-grade10-h2-four-source-independent-audit-v1','passed':True,
             'rows':details,'determinant':det,'N1_complete_raw_columns_per_row':636,
             'source_names':names,'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in paths},
             'scope':'All four actual height-two channels on common A prime; independent full PBW reverse rows, graded right-Q, direct transpose rotor and four-row determinant. Complete ambient N1 raw weight zero bound. Forces four height-two coefficients after unique height-zero gate. No full C_sigma kernel or later-height claim.'}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),det)

if __name__=='__main__':main()
