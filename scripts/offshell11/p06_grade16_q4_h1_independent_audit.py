#!/usr/bin/env python3
"""Independent sparse replay of the grade16 q4 first-height two-row gate."""
from __future__ import annotations

import hashlib
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np

import p06_grade16_h3_hook_target_preflight as common
import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
import p06_selector_split_to_unit_fock_adapter as rotor_api
import p06_selector_split_to_unit_physical_adapter_audit as physical
import vector_grade14_transverse_scalar_coordinate_charge_dual as join_api
from p06_selector_exterior_block_rotor import transform

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
JETS=P06/'actual-image-curvature-fourform-grade16-aux-hook-common-jets.json'
N0=P06/'actual-image-selector-n0-total768-highest-physical-sources.json'
PRIMARY=P06/'actual-image-curvature-fourform-grade16-q4-h1-selector-gate.json'
FULL13=P06/'actual-image-curvature-fourform-grade16-full13-stream-rank.json'
GEOMETRIC=P06/'actual-image-curvature-fourform-grade16-geometric-common-parameter-jets.json'
EXTRA=P06/'actual-image-curvature-fourform-grade16-q1-q3-common-parameter-jets.json'
OUT=P06/'actual-image-curvature-fourform-grade16-q4-h1-independent-audit.json'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def mul(x,y):return (x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0])

def native_operator(records,unit_state,rotor,join):
    inverse=rotor_api.inverse_unit_state(unit_state,rotor)
    ket=defaultdict(lambda:[Fraction(0),Fraction(0)])
    for (right_active,radial),scalar in inverse.items():
        scalar*= -1 if (right_active.bit_count()*radial.bit_count())&1 else 1
        phase=-1 if (right_active&0xaa).bit_count()&1 else 1
        for left,right,re,im in records:
            right_coeff=join[right].get(right_active^255)
            if right_coeff is None:continue
            product=mul((re,im),right_coeff)
            for active,active_coeff in join[left].items():
                z=mul(product,active_coeff)
                cell=ket[(active,radial)]
                cell[0]+=scalar*phase*z[0]
                cell[1]+=scalar*phase*z[1]
    return {k:tuple(v) for k,v in ket.items() if v[0] or v[1]}

def f_row(ket,out,rotor,pbw,inverse):
    states,starts,sizes,offsets,matrix=pbw
    result=[Fraction(0),Fraction(0)]
    for (active,radial),value in ket.items():
        for state,amplitude in physical.physical_basis(active,radial,rotor).items():
            idx=inverse[state]
            for j in range(sizes[idx]):
                target=starts[idx]+j
                if states[target]!=out:continue
                coefficient=matrix[offsets[idx]+j]
                assert coefficient%256==0
                coefficient=coefficient//256+(660 if target==idx else 0)
                result[0]+=value[0]*amplitude*coefficient
                result[1]+=value[1]*amplitude*coefficient
    return result

def main():
    jets=json.loads(JETS.read_text());n0=json.loads(N0.read_text());primary=json.loads(PRIMARY.read_text())
    assert jets['passed'] and n0['passed'] and primary['passed']
    full13=json.loads(FULL13.read_text());geometric=json.loads(GEOMETRIC.read_text());extra=json.loads(EXTRA.read_text())
    assert full13['passed'] and geometric['passed'] and extra['passed']
    assert all(row['lowest_h']>=3 for row in geometric['rows'])
    assert all(all(block['height']>=3 for block in row['blocks']) for row in extra['rows'])
    for branch in ('plus','minus'):
        kernel=full13['branch_results'][branch]['integer_kernel_basis']
        assert len(kernel)==10 and sorted(set((row[10],row[11]) for row in kernel if row[10] or row[11]))==[(0,114),(19,0)]
    raw=fock.GAMMA.read_bytes();gamma=np.frombuffer(raw,dtype='<i2',count=11*32*32,offset=72).astype(np.int64).reshape(11,32,32)
    forward=np.eye(32,dtype=np.int64)+gamma[0]@(gamma[1]+gamma[6])
    pbw=fock.load_pbw();inverse={state:i for i,state in enumerate(pbw[0])}
    q4=[]
    for copy in (1,2):
        item=next(e for e in jets['entries'] if e['label']=='20010' and e['copy']==copy)
        block=next(b for b in item['blocks'] if b['height']==1)
        assert block['N']==1 and block['s_order']==0
        path=ROOT/block['split_payload'];assert sha(path)==block['split_payload_sha256']
        src=transform(common.read(path),forward)
        q4.append((src,fock.terms(sorted(src.items()))))
    rotor=rotor_api.load_h();_,join=join_api.read_join()
    matrix=[];corr=[];supports=[]
    for inp,out in ((54817,26898),(6169,5739)):
        row=[];row_support=[]
        for src,prepared in q4:
            after,image,checks=common.action(prepared,sorted(src.items()),pbw,inverse,inp)
            row.append(image.get(out,0));row_support.append([len(after),len(image),checks])
        matrix.append(row);supports.append(row_support)
        c=[]
        for item in n0['entries']:
            ket=native_operator(item['typed_free_records'],inp,rotor,join)
            value=f_row(ket,out,rotor,pbw,inverse)
            assert value==[0,0]
            c.append([item['sector'],len(ket),*[str(x) for x in value]])
        corr.append(c)
    assert matrix==[[98841600,0],[0,-1267200]]
    determinant=matrix[0][0]*matrix[1][1]-matrix[0][1]*matrix[1][0]
    assert determinant==-125252075520000
    assert matrix==[r['q4_copy1_copy2_target'] for r in primary['rows']]
    receipt={'schema':'p06-grade16-q4-h1-independent-audit-v1','passed':True,
             'target_matrix':matrix,'target_determinant':determinant,
             'complete_N0_correction_rows':corr,'target_support_checks':supports,
             'basis_contract':'Exact N0 total768 ambient multiplicity is two, sectors 84x128 and 128x84. Both included.',
             'scope':'Independent first-height h1 two-copy target rank and complete ambient N0 zero-row replay on common A\'. This forces q4 coefficients zero within the fixed grade16 strict regular source family; no higher-height conclusion.',
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (JETS,N0,PRIMARY,FULL13,GEOMETRIC,EXTRA,fock.PBW,fock.GAMMA,join_api.JOIN)}}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),matrix,determinant)

if __name__=='__main__':main()
