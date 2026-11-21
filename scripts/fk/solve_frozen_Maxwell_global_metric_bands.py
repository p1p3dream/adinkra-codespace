#!/usr/bin/env python3
"""Exact Gaussian integer coefficients of the two global wrong Maxwell bands."""

import argparse
from fractions import Fraction as Q
from itertools import combinations_with_replacement
import json
from math import lcm
from pathlib import Path

import numpy as np

from evaluate_frozen_Maxwell_top_metric import (
    MASK30, MASK_INDEX, P, I, FULL, SYM, SYM_ID, bit_labels,
    wedge_sign, seal_inputs,
)
from seal_corrected_line_generic_cubic_origin import coo
from stage_frozen_Maxwell_top_intertwiners import action_basis, gamma_matrices


def check_integer(a):
    assert np.array_equal(a.real,a.real.round()) and np.array_equal(a.imag,a.imag.round())
    assert np.max(np.abs(a.real),initial=0)<2**53 and np.max(np.abs(a.imag),initial=0)<2**53
    return a


def matmul(a,b):
    a_max=int(np.max(np.abs(a.real),initial=0)+np.max(np.abs(a.imag),initial=0))
    b_max=int(np.max(np.abs(b.real),initial=0)+np.max(np.abs(b.imag),initial=0))
    assert a_max*b_max*a.shape[-1]<2**53
    return check_integer(a@b)


def exact_metric_setup(data):
    cl=data['Clifford']
    _,_,_,_,s,v,h=action_basis(cl)
    norms=np.sum(np.abs(s)**2,axis=0).round().astype(np.int64)
    den=lcm(*(int(z) for z in norms))
    sd=check_integer(s.conj().T*(den//norms[:,None]))
    assert np.array_equal(matmul(s,sd),den*np.eye(32))
    T=np.zeros((32,320,66),dtype=np.complex128)
    for c,col in enumerate(data['literal_metric']['typed_H_columns']):
        for d,k,(vr,_,vi,vden) in col:
            assert vr==0 and 16%vden==0
            T[d,c,k]+=1j*vi*(16//vden)
    X=matmul(h[1:].reshape(320,320).T,T.transpose(1,0,2).reshape(320,32*66))
    A=matmul(sd,X.reshape(320,32,66).transpose(1,0,2).reshape(32,320*66))
    charge=np.zeros((32,32),dtype=np.int64)
    for j,(i,c) in enumerate(cl['C_inverse_columns']):
        charge[i,j]=-c
    B=1j*matmul(s.T,matmul(matmul(charge,gamma_matrices(cl)),s))
    assert np.array_equal(B,B.transpose(0,2,1))
    return v,den,A.reshape(32,320,66),B


def h_coefficients(v,den,A,B,coords,col,lab):
    h32=np.zeros(66,dtype=np.complex128)
    h30=np.zeros((len(MASK30),66,11),dtype=np.complex128)
    mult=lcm(*(d for _,_,d in col))
    assert max(abs(c*(mult//d)) for _,c,d in col)<2**24
    l1=sum(abs(c*(mult//d)) for _,c,d in col)
    Amax=np.max(np.abs(A.real))+np.max(np.abs(A.imag))
    # A fixed output word receives at most one wedge from a source word.
    # The chart has four terms, each with at most three momentum coefficients
    # reaching the same reduced cubic monomial. Include a factor of two for A.
    assert l1*(64*den if lab=='scale30p' else Amax)*32<2**53
    scale=np.array([2 if a==b==0 else -2 if a==b else 0 for a,b in SYM])
    for i,c,d in col:
        m,h,p=coords[i]
        c*=mult//d
        if lab=='scale30p':
            h30[MASK_INDEX[m]-1]+=c*(32*den)*scale[:,None]*v[:,p]
            continue
        for s in bit_labels(FULL^m):
            w=2*c*wedge_sign(s,m)*A[s,h]
            r=m|(1<<s)
            if lab=='H31':
                assert r==FULL
                h32+=w
            else:
                h30[MASK_INDEX[r]-1]+=w[:,None]*v[:,p]
        if lab=='H31':
            X=matmul(B,A[:,h]).transpose(1,2,0)
            assert l1*(np.max(np.abs(X.real))+np.max(np.abs(X.imag)))*128<2**53
            for s in bit_labels(m):
                h30[MASK_INDEX[m^(1<<s)]-1]+=c*wedge_sign(s,m)*X[s]
    return check_integer(h32),check_integer(h30),mult*(32*den)


def null_monomials(parts):
    """Reduce p0^2 modulo -p0^2 + sum_{i>0} p_i^2."""
    if parts.count(0)<2:
        yield tuple(sorted(parts))
    else:
        tail=list(parts)
        tail.remove(0)
        tail.remove(0)
        for a in range(1,11):
            yield tuple(sorted((*tail,a,a)))


def literal_rows(h32,h30):
    for row,(i,j) in enumerate(combinations_with_replacement(range(1,11),2)):
        terms=((i,j,0,0,1),(0,j,0,i,-1),(0,i,0,j,-1),(0,0,i,j,1))
        flat={}
        poly={}
        for x,y,a,b,c in terms:
            slot=SYM_ID[x,y]
            if h32[slot]:
                for powers in null_monomials((a,b)):
                    flat[powers]=flat.get(powers,0)+c*h32[slot]
            for z in range(11):
                coeff=h30[:,slot,z]
                if not coeff.any():
                    continue
                for powers in null_monomials((a,b,z)):
                    if powers not in poly:
                        poly[powers]=c*coeff
                    else:
                        poly[powers]+=c*coeff
        for powers,s in flat.items():
            if s:
                yield (FULL,row,*powers),(int(s.real),int(s.imag))
        for powers,a in poly.items():
            for k in np.flatnonzero(a):
                s=a[k]
                yield (MASK30[k],row,*powers),(int(s.real),int(s.imag))


def gmul(a,b):
    x,y=a; r,s=b
    return x*r-y*s,x*s+y*r


def gsub(a,b):
    return a[0]-b[0],a[1]-b[1]


def gdiv(a,b):
    w=b[0]*b[0]+b[1]*b[1]
    return tuple(Q(x)/w for x in gmul(a,(b[0],-b[1])))


def nonzero(a):
    return any(a)


def exact_kernel(rows,cols):
    piv={}
    for a in rows:
        x=dict(a)
        while x:
            k=min(x)
            c=x[k]
            if k not in piv:
                piv[k]={j:gdiv(z,c) for j,z in x.items()}
                break
            else:
                for j,v in piv[k].items():
                    w=gsub(x.get(j,(0,0)),gmul(c,v))
                    if nonzero(w):
                        x[j]=w
                    else:
                        x.pop(j,None)
    free=[k for k in range(cols) if k not in piv]
    basis=[]
    for f in free:
        x={f:(Q(1),Q(0))}
        for k,a in sorted(piv.items(),reverse=True):
            w=(0,0)
            for j,c in a.items():
                if j in x:
                    w=gsub(w,gmul(c,x[j]))
            if nonzero(w):
                x[k]=w
        for a in rows:
            w=(0,0)
            for j,c in a.items():
                if j in x:
                    w=gsub(w,gmul(c,x[j]))
            assert not nonzero(w)
        basis.append([[j,str(a),str(b)] for j,(a,b) in sorted(x.items())])
    return len(piv),basis


def run(results,stage,kernel,out):
    hashes,data=seal_inputs(results,stage,kernel)
    V,den,A,B=exact_metric_setup(data)
    cols=[]
    scales=[]
    for lab in ('H31','H29p','scale30p'):
        case=data['stage']['cases'][lab]
        for col in data['exact_kernel']['cases'][lab]['kernel_basis']:
            h32,h30,s=h_coefficients(V,den,A,B,case['coordinate_basis'],col,lab)
            cols.append(dict(literal_rows(h32,h30)))
            scales.append(s)
    keys=sorted(set().union(*cols))
    rows=[{j:col[k] for j,col in enumerate(cols) if k in col} for k in keys]
    rank,basis=exact_kernel(rows,len(cols))
    wire=coo(out/'global-wrong-metric.coo',
             [{j:(a+I*b)%P for j,k in enumerate(keys) if k in c for a,b in [c[k]]}
              for c in cols],len(rows))
    obj=dict(schema='11d-frozen-Maxwell-global-wrong-metric-v1',input_sha256=hashes,
             rank_over_Qi=rank,kernel_dimension=len(basis),kernel_in_scaled_B5_basis=basis,
             column_multipliers_to_make_Gaussian_integer=scales,
             exact_nonzero_rows=[[list(key),r] for key,r in zip(keys,rows,strict=True)],
             coo=wire)
    (out/'global-wrong-metric.json').write_text(json.dumps(obj,separators=(',',':'),sort_keys=True)+'\n')
    print(len(rows),len(cols),rank,len(basis),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('results','stage','kernel','out'):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    run(a.results,a.stage,a.kernel,a.out)
