#!/usr/bin/env python3
"""Independent five-row grade-ten height-four target and correction audit."""
from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
from pathlib import Path
import hashlib
import itertools
import json

import numpy as np

import p06_grade10_q5_h2_independent_audit as reader
import p06_grade10_h0_independent_audit as fock_audit
import p06_grade10_h2_four_source_independent_audit as rotor
import p06_grade24_h3_f1_probe as pbw_api

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
OUT=P06/'actual-image-curvature-fourform-grade10-h4-five-row-independent-audit.json'
ROWS=((54817,26898),(5864,27070),(27031,5739),(6169,5739),(46241,27058))

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def rank(rows):
    basis={}
    for row in rows:
        work={i:Fraction(v) for i,v in enumerate(row) if v}
        for pivot in sorted(basis):
            c=work.get(pivot,0)
            if not c:continue
            for j,v in basis[pivot].items():
                z=work.get(j,0)-c*v
                if z:work[j]=z
                else:work.pop(j,None)
        if work:
            pivot=min(work);s=work[pivot]
            basis[pivot]={i:v/s for i,v in work.items()}
    return len(basis)

def main():
    inv_path=P06/'actual-image-curvature-fourform-grade10-h4-eleven-source-inventory.json'
    target_path=P06/'actual-image-curvature-fourform-grade10-h4-eleven-source-dual-target-preflight.json'
    gate_path=P06/'actual-image-curvature-fourform-grade10-h4-five-row-necessary-gate.json'
    jets_audit_path=P06/'actual-image-curvature-fourform-grade10-h4-inventory-rotor-independent-audit.json'
    provenance_path=P06/'actual-image-curvature-fourform-grade10-q4-theta18-30100-source-independent-audit.json'
    n3_paths=[P06/f'actual-image-selector-grade18-h4-n3-{word}-row-independent-audit.json'
              for word in ('first','second','third')]+[
              P06/'actual-image-selector-grade14-h4-n3-first-raw-independent-audit.json',
              P06/'actual-image-selector-grade14-h4-n3-second-raw-independent-audit.json']
    n1_paths=[P06/'actual-image-selector-grade18-h4-n1-weight-row-shortcut.json',
              P06/'actual-image-selector-grade14-h2-n1-weight-row-independent-audit.json']
    paths=[inv_path,target_path,gate_path,jets_audit_path,provenance_path,*n3_paths,*n1_paths]
    inv,target,gate,jets_audit,provenance,*rest=[json.loads(p.read_text()) for p in paths]
    assert all(x['passed'] for x in (inv,target,gate,jets_audit,provenance,*rest))
    entries=inv['entries'];names=[e['name'] for e in entries]
    assert names==target['source_names'] and len(names)==11
    groups=defaultdict(list)
    for e in entries:
        p=ROOT/e['split_payload'];paths.append(p)
        magic=b'P06H10J1' if e['theta_degree']==18 else b'P06H14J1' if e['theta_degree']==22 else b'P06H18J1'
        source=reader.read(p,magic)
        assert len(source)==e['split_terms']
        groups[e['formal_degree'],e['radical_degree']].append((e['name'],source))
    assert {key:len(v) for key,v in groups.items()}=={(14,4):6,(10,2):4,(6,0):1}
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
            raw=matrix[offsets[idx]+j];assert raw%256==0
            factor=raw//256+(660 if oi==idx else 0)
            if factor:reverse[out].append((state,factor))
    rows=[];details=[]
    for inp,out in ROWS:
        right=defaultdict(int)
        for gen,sign in ((0,1),(16,-1)):
            coef,state=fock_audit.generator_action(gen,inp)
            if coef:right[state]+=sign*coef
        values={};stats={}
        for (degree,radical),sources in groups.items():
            functional=defaultdict(int)
            for state,right_factor in right.items():
                for middle,fhat_factor in reverse[out]:
                    for mask in rotor.allowed_masks(state,middle,degree):
                        value=fock_audit.action(state,[fock_audit.term_prepare(mask,1)]).get(middle,0)
                        if value:functional[mask]+=right_factor*fhat_factor*value
            functional={m:v for m,v in functional.items() if v}
            dual=rotor.transpose_rotor(functional,options,degree,radical)
            stats[f'd{degree}n{radical}']=[len(functional),len(dual)]
            scale=1<<(degree//2)
            for name,source in sources:
                numerator=sum(source.get(mask,0)*coef for mask,coef in dual.items())
                assert numerator%scale==0
                values[name]=numerator//scale
        row=[values[name] for name in names]
        expected=next(x for x in target['rows'] if (x['input'],x['output'])==(inp,out))
        assert row==[expected['source_values'][name] for name in names]
        rows.append(row);details.append({'input':inp,'output':out,'values':row,'functional_support':stats})
        print(inp,out,row,flush=True)
    assert rank(rows)==5
    det=rotor.determinant([row[:5] for row in rows])
    assert det==gate['first_five_source_columns_minor']==8550332042477398655659133134985672785920000000000
    n3=rest[:5];n1=rest[5:]
    for pair,receipt in zip(ROWS,n3):
        selected=[e for e in receipt['entries'] if
                  (e.get('unit_input_output')==list(pair) or
                   (e.get('unit_input')==pair[0] and e.get('unit_output')==pair[1]))
                  and 'sector' in e]
        assert len(selected)==5
        assert all(e.get('all_rows_zero',e.get('first_nonzero_raw_weight_basis') is None) for e in selected)
        assert [e.get('raw_target_weight_columns',e.get('target_weight_columns_scanned_until_first_hit'))
                for e in selected]==[1197,2447,2447,4791,13602]
    for pair in ROWS[:3]:
        selected=[e for e in n1[0]['entries'] if e.get('unit_input')==pair[0]
                  and e.get('unit_output')==pair[1] and 'sector' in e]
        assert len(selected)==5 and all(e['first_nonzero_raw_weight_basis'] is None for e in selected)
    for pair in ROWS[3:]:
        e=next(x for x in n1[1]['rows'] if (x['input'],x['output'])==pair)
        assert e['raw_weight_counts']==[24,63,63,135,351]
    paths.extend((gamma_path,pbw_api.PBW))
    receipt={'schema':'p06-grade10-h4-five-row-independent-audit-v1','passed':True,
             'source_channels':11,'target_rank':5,'first_five_minor':det,
             'selected_rows':details,'N3_complete_raw_columns_per_row':24484,
             'N1_complete_raw_columns_per_row':636,
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in paths},
             'scope':'Independent exact right-Q/full PBW/transpose rotor on five selected rows for eleven actual h4 channels, with complete prior N3 and sN1 ambient raw-weight zeros. Five necessary linear relations only; q4 20010 archive provenance separately pending, C_sigma and later heights open.'}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),det)

if __name__=='__main__':main()
