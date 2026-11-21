#!/usr/bin/env python3
"""Evaluate the two unwanted metric bands on the exhaustive Maxwell frame."""

import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path

import numpy as np

from seal_corrected_line_generic_cubic_origin import coo
from solve_descendant_prolongations import echelon
from stage_frozen_Maxwell_top_intertwiners import action_basis, gamma_matrices, FULL

P=257
I=16
P2_INV=pow(2,-1,P)
assert I*I%P==P-1
SYM=tuple(combinations_with_replacement(range(11),2))
SYM_ID={xy:j for j,xy in enumerate(SYM)}
MASK30=tuple(FULL^(1<<a)^(1<<b) for a,b in combinations(range(32),2))
MASK_INDEX={v:i for i,v in enumerate((FULL,)+MASK30)}


def residue(r,s):
    return r*pow(s,-1,P)%P


def complex_residues(v):
    out=[]
    for w in v.flat:
        a,b=w.real.as_integer_ratio()
        c,d=w.imag.as_integer_ratio()
        out.append((residue(a,b)+I*residue(c,d))%P)
    return np.array(out,dtype=np.int64).reshape(v.shape)


def bit_labels(m):
    while m:
        b=m&-m
        yield b.bit_length()-1
        m^=b


def wedge_sign(d,m):
    return (-1)**(m&((1<<d)-1)).bit_count()


def readout(p):
    R=np.zeros((66,55),dtype=np.int64)
    for k,(a,b) in enumerate(combinations_with_replacement(range(1,11),2)):
        for i,j,c in ((a,b,p[0]**2),(0,b,-p[a]*p[0]),(0,a,-p[b]*p[0]),(0,0,p[a]*p[b])):
            R[SYM_ID[i,j],k]+=c
    return R


def seal_inputs(root,stage,kernel):
    p=root/'physical-fk-pure-primitive-source-20261119'
    files={
        'literal_metric':p/'null-metric-clifford-fixture.json',
        'Clifford':p/'null-clifford-section-complete-fixture.json',
        'stage':stage,'exact_kernel':kernel}
    identity={k:sha256(f.read_bytes()).hexdigest() for k,f in files.items()}
    data={k:json.loads(f.read_text()) for k,f in files.items()}
    assert data['stage']['fixture_sha256']==identity['Clifford']
    assert data['exact_kernel']['raw_stage_sha256']==identity['stage']
    assert data['literal_metric']['h_component_labels']==list(map(list,SYM))
    return identity,data


def init(data):
    cl=data['Clifford']
    _,_,_,_,SP,VC,H=action_basis(cl)
    vi=complex_residues(VC)
    si=complex_residues(SP)
    sd=complex_residues(SP.conj().T/np.sum(np.abs(SP)**2,axis=0).round()[:,None])
    h=complex_residues(H[1:].reshape(320,320))
    assert np.array_equal((si@sd)%P,np.eye(32,dtype=np.int64))
    T=np.zeros((32,320,66),dtype=np.int64)
    for c,col in enumerate(data['literal_metric']['typed_H_columns']):
        for d,k,(vr,_,vi0,den) in col:
            assert vr==0
            T[d,c,k]=(T[d,c,k]+I*residue(vi0,den))%P
    g=complex_residues(gamma_matrices(cl))
    charge=np.zeros((32,32),dtype=np.int64)
    for j,(i,c) in enumerate(cl['C_inverse_columns']):
        charge[i,j]=-c
    return (vi,si,sd,h,T,(charge@g)%P)


def coefficients(data,values):
    ans=[]
    for label in ('H31','H29p','scale30p'):
        coords=data['stage']['cases'][label]['coordinate_basis']
        _,k_h,k_p=[label[0],label.startswith('H'),label.endswith('p')]
        for col in data['exact_kernel']['cases'][label]['kernel_basis']:
            x=[]
            for i,z,num in col:
                m,h,p=coords[i]
                c=(residue(z,num)*(values[p] if k_p else 1))%P
                if c:
                    x.append((m,h,c))
            ans.append((label,k_h,x))
    return ans


def metric_at(data,ops,p):
    V,S,Sinv,H,T,trans=ops
    B=(I*P2_INV*(S.T@np.einsum('a,aij->ij',p,trans)@S))%P
    assert np.array_equal(B,B.T)
    C=(T@readout(p))%P
    # (cartesian D, cartesian H, R chart) -> (Cartan D, Cartan H, R chart)
    X=(H.T @ C.transpose(1,0,2).reshape(320,32*55))%P
    Y=(Sinv @ X.reshape(320,32,55).transpose(1,0,2).reshape(32,320*55))%P
    A=Y.reshape(32,320,55)
    scale=np.array([2 if a==b==0 else -2 if a==b else 0 for a,b in SYM])
    Z=scale@readout(p)
    values=p@V
    cols=[]
    for lab,k_h,x in coefficients(data,values):
        R=np.zeros((len(MASK_INDEX),55),dtype=np.int64)
        for m,h,c in x:
            if not k_h:
                R[MASK_INDEX[m]]+=c*Z
                continue
            for d in bit_labels(FULL^m):
                R[MASK_INDEX[m|(1<<d)]]+=c*wedge_sign(d,m)*A[d,h]
            if lab=='H31':
                Q=(B.T @ A[:,h])%P
                for d in bit_labels(m):
                    R[MASK_INDEX[m^(1<<d)]]+=c*wedge_sign(d,m)*Q[d]
        cols.append(R.flatten()%P)
    return np.stack(cols,axis=1)


def digest(f):
    return sha256(f.read_bytes()).hexdigest()


def metric_run(root,stage,kernel,out):
    out.mkdir(parents=True,exist_ok=True)
    hashes,data=seal_inputs(root,stage,kernel)
    ops=init(data)
    points=[tuple(1 if i in (0,k) else 0 for i in range(11)) for k in (1,3,5,7,9)]
    maps=[metric_at(data,ops,np.array(p,dtype=np.int64)) for p in points]
    mat=np.concatenate(maps,axis=0)
    rows=np.flatnonzero(np.any(mat,axis=1))
    C=mat[rows]
    cols=[{i:int(x) for i,x in enumerate(a) if x} for a in C.T]
    # GPU handles the exact field rank. Keep exact coordinate addresses.
    m=coo(out/'wrong-metric.coo',cols,len(C))
    (out/'wrong-metric.json').write_text(json.dumps(dict(
        schema='11d-frozen-Maxwell-B5-wrong-metric-bands-v1',input_sha256=hashes,
        null_anchors=points,metric_chart='R_(0i,0j) i,j > 0, all 55 at each PBW word',
        cartan_PBW_exterior_masks=[FULL,*MASK30],coo=m,row_address_indices=rows.tolist(),
        nonzero_rows_by_point=list(map(lambda x:int(np.count_nonzero(np.any(x,axis=1))),maps))),
        indent=2,sort_keys=True)+'\n')
    print(m,flush=True)


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    for key in ('results','stage','kernel','out'):
        ap.add_argument(key,type=Path)
    a=ap.parse_args()
    metric_run(a.results,a.stage,a.kernel,a.out)
