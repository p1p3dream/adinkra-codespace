#!/usr/bin/env python3
"""Transport a complete exact B5 Weyl-projected column back to the fixed null pair."""
import argparse
from fractions import Fraction
from itertools import product
from math import gcd
from pathlib import Path
import json

import numpy as np

from frozen_Maxwell_signed_limbs import encode_signed
from stage_frozen_Maxwell_B5_endpoint import root_matrices, rotor, sh


def exponent(z):
    x,y=Fraction(float(z.real)),Fraction(float(z.imag))
    assert bool(x)!=bool(y)
    c=x or y
    a,b=abs(c.numerator),c.denominator
    assert a&(a-1)==b&(b-1)==0
    return a.bit_length()-b.bit_length(),(0 if x else 1)+(2 if c<0 else 0)


def inverted(a):
    t=[None]*len(a)
    for s,(dest,phase) in enumerate(a):
        e,k=exponent(phase)
        t[dest]=(s,-e,-k%4)
    assert all(v is not None for v in t)
    return t


def run(fixture,table,grade,packet,meta,probe_key,probe_value,expect,out):
    data,f=root_matrices(json.loads(fixture.read_text()))
    sw,vw,hw,*_=data
    sv,vv=rotor(data)
    s=inverted(sv)
    v=inverted(vv)
    H=[]
    for j in range(320):
        a,b=divmod(j,32)
        q,e,k=v[a+1]
        u,h,p=s[b]
        assert q>0
        H.append(((q-1)*32+u,e+h,(k+p)%4))
    with table.open() as file:
        den=int(next(file).strip())
        qp=np.loadtxt(file,dtype=np.int64)
    n=len(qp)
    words=(qp[:,0]>>9).astype(np.uint32)
    hi0=qp[:,0]&511
    assert np.all(np.bitwise_count(words)==grade) and int(hi0.max())<320
    assert np.all(qp[1:,0]>qp[:-1,0]) and np.all(qp[:,1])
    o=np.zeros(n,dtype=np.uint32)
    weight=np.zeros((n,5),np.int16)
    h=np.array(H,dtype=np.int16)[hi0]
    d=h[:,1].copy(); k=h[:,2].copy()
    for j,(dest,e,phase) in enumerate(s):
        mask=(words>>np.uint32(j))&1
        o|=mask<<np.uint32(dest)
        d+=mask.astype(np.int16)*e
        prev=sum(1<<b for b in range(j) if s[b][0]>dest)
        parity=(np.bitwise_count(words&np.uint32(prev))&1).astype(np.int16)
        k+=mask.astype(np.int16)*(phase+2*parity)
        weight+=mask[:,None].astype(np.int16)*np.asarray(sw[dest],dtype=np.int16)
    weight+=np.array(hw,dtype=np.int16)[h[:,0]]
    power=(31-grade)//2
    assert np.all(weight==np.array([2,2,2,2-2*power,0],dtype=np.int16))
    phase=int(k[0]%2)
    assert np.all(k%2==phase),'rotor output is not real up to one global phase'
    size=int(d.min())
    q=[(-int(a) if (int(f)-phase)%4 else int(a)) << (int(b)-size)
       for a,b,f in zip(qp[:,1],d,k,strict=True)]
    common=gcd(*(q[:100]))
    for x in q[100:]:
        if common==1:break
        common=gcd(common,x)
    q=[a//common for a in q]
    key=(o.astype(np.uint64)<<9)|h[:,0].astype(np.uint64)
    vi=np.argsort(key)
    key=key[vi]
    assert np.all(key[1:]>key[:-1]) and np.all(np.bitwise_count(o)==grade)
    q=[q[i] for i in vi]
    coord=np.zeros((n,3),dtype=np.uint32)
    coord[:,0]=(key>>9).astype(np.uint32); coord[:,1]=(key&511).astype(np.uint32)
    b=np.load(probe_key)['keys'] if probe_key.suffix=='.npz' else np.fromfile(probe_key,dtype='<u4').reshape(-1,3)[:56]
    f=json.loads(probe_value.read_text())
    vv=f.get('coefficients',f.get('exact_coefficients'))
    assert len(vv)==len(b)
    result=[Fraction(0),Fraction(0)]
    for (m,j,_),(a,c) in zip(b,vv,strict=True):
        x=(int(m)<<9)|int(j)
        p=int(np.searchsorted(key,np.uint64(x)))
        if p<n and int(key[p])==x:
            result=[z+q[p]*Fraction(v) for z,v in zip(result,(a,c),strict=True)]
    wanted=json.loads(expect.read_text())
    a,b=map(Fraction,wanted.get('literal_D25_row_zero_readout',wanted.get('open_pair_A16_Cartan_bottom_face_exact')))
    scale=Fraction(den,common)*Fraction(2)**(-size)
    if phase:a,b=b,-a
    assert result==[scale*a,scale*b]
    out.mkdir(parents=True,exist_ok=True)
    file=out/f'H{grade}.npz'
    np.savez_compressed(file,coordinates=coord,**encode_signed(q,(n,1)))
    row=dict(schema='11d-frozen-H-projected-column-fixed-null-pair-v1',grade=grade,momentum_degree=power,
             source_columns=1,open_pair_coordinates=n,output_operand=file.name,output_sha256=sh(file),
             original_projector_sha256=sh(table),calibration_receipt_sha256=sh(expect),
             scale_after_reversing_rotor=str(scale),removed_phase_i=phase,verified_literal_probe=list(map(str,result)),
             largest_coefficient_bits=max(abs(v).bit_length() for v in q))
    (out/f'H{grade}-transfer.json').write_text(json.dumps(row,indent=2,sort_keys=True)+'\n')
    print('fixed null',grade,n,row['verified_literal_probe'],row['largest_coefficient_bits'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('fixture','table'):p.add_argument(k,type=Path)
    p.add_argument('grade',type=int)
    for k in ('probe_key','probe_value','expect','out'):p.add_argument(k,type=Path)
    a=p.parse_args()
    run(a.fixture,a.table,a.grade,None,None,a.probe_key,a.probe_value,a.expect,a.out)
