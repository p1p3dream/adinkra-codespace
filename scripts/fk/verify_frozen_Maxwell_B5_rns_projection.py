#!/usr/bin/env python3
"""Checked four-prime reconstruction of an exact B5 highest vector."""
import argparse
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
import json
import numpy as np

from stage_frozen_Maxwell_B5_frame import sha
from seal_frozen_Maxwell_B5_frame import dump


PRIMES=(65521,65519,65497,65479)


def certify_primes():
    assert len(PRIMES)==len(set(PRIMES)) and all(
        2<p<65536 and all(p%d for d in range(2,isqrt(p)+1)) for p in PRIMES)


def stage(plan,out):
    certify_primes()
    words=plan.read_text().splitlines()
    head=words[0].split(); n=int(head[1]); assert n==25
    grade=19 if head[0]=='FK_AST_B5_Q1' else int(head[2])
    assert head[0] in ('FK_AST_B5_Q1','FK_AST_B5_Q2')
    out.mkdir(parents=True,exist_ok=True)
    f={}
    for p in PRIMES:
        j=1; S=[f'FK_AST_B5_2 {p} {n} {grade}']
        for _ in range(n):
            cap,shift,simple,de,df=map(int,words[j].split());j+=1
            S.append(f'{cap} {shift} {simple}')
            for d in (de,de,df,df):
                length=int(words[j]);j+=1; S.append(str(length))
                for x in words[j:j+length]:
                    a,b,c=map(int,x.split())
                    z=c*pow(d,-1,p)%p
                    assert z!=0
                    S.append(f'{a} {b} {z}')
                j+=length
        n0=int(words[j]);j+=1;S.append(str(n0))
        for x in words[j:j+n0]:
            m,h,z=x.split();u=Q(z)
            S.append(f'{m} {h} {u.numerator*pow(u.denominator,-1,p)%p}')
        j+=n0
        n1=int(words[j]);j+=1;S.append(str(n1))
        for x in words[j:j+n1]:S.append(x+' 1')
        assert j+n1==len(words)
        w=out/f'{p}.plan'
        w.write_text('\n'.join(S)+'\n')
        f[str(p)]={'plan':w.name,'sha256':sha(w)}
    dump(out/'rns-plan.json',dict(schema='11d-frozen-B5-projector-unsigned-residue-plan-v1',
         exact_plan_sha256=sha(plan),grade=grade,primes=PRIMES,field_plans=f))


def lift(root,den,out):
    certify_primes()
    S=json.loads((root/'rns-plan.json').read_text())
    assert tuple(S['primes'])==PRIMES and den>0
    K=[]
    checks={}
    coords=np.zeros(0,dtype=np.uint64)
    for p in PRIMES:
        p0=root/S['field_plans'][str(p)]['plan']
        assert sha(p0)==S['field_plans'][str(p)]['sha256']
        q=root/f'{p}.projected.bin'
        m=json.loads((root/f'{p}.json').read_text())
        assert m['prime']==p and m['simple_raises_zero']==5 and den%p
        A=np.fromfile(q,dtype=[('key','<u8'),('value','<u4')])
        a=A['key'];v=A['value']
        assert len(a)==m['final_support'] and np.all(a[1:]>a[:-1]) and np.all((0<v)&(v<p))
        coords=np.union1d(coords,a)
        K.append(A)
        checks[str(p)]=sha(q)
    u=np.zeros(len(coords),dtype=np.uint64);prod=1
    for p,A in zip(PRIMES,K,strict=True):
        v=np.zeros(len(coords),dtype=np.uint64)
        pos=np.searchsorted(coords,A['key'])
        v[pos]=(A['value'].astype(np.uint64)*(den%p))%p
        d=(v+p-u%p)*pow(prod,-1,p)%p
        assert prod*p<2**64
        u=u+prod*d;prod*=p
    x=np.where(u>prod//2,u-np.uint64(prod),u).view(np.int64)
    assert np.all(x!=0) and np.all(x>-(prod//2)) and np.all(x<=prod//2)
    with out.open('w') as w:
        print(den,file=w)
        np.savetxt(w,np.stack((coords.view(np.int64),x),axis=1),fmt='%d\t%d')
    dump(root/'rns-lift.json',dict(schema='11d-frozen-B5-provisional-CRT-numerator-lift-v1',
         modulus=str(prod),denominator=str(den),support=len(coords),prime_exports=checks,
         largest_coefficient=max(abs(int(x.min())),int(x.max())),candidate_sha256=sha(out),
         scope='Provisional lift only. Confirm all exact raising equations and compare the characteristic-257 frame.'))
    print('lifted',len(coords),'coordinates with an inferred shared denominator',den,flush=True)


def compare(cpu,lift):
    def read(f):
        with f.open() as h:
            M=int(h.readline())
            a=np.loadtxt(h,dtype=np.int64).reshape(-1,2)
        return M,a
    d,A=read(cpu);e,B=read(lift)
    assert np.array_equal(A[:,0],B[:,0])
    C=np.gcd(d,e)
    p,q=d//C,e//C
    b=max(abs(int(A[:,1].min())),int(A[:,1].max()))*q
    c=max(abs(int(B[:,1].min())),int(B[:,1].max()))*p
    assert max(b,c)<2**63 and np.array_equal(A[:,1]*q,B[:,1]*p)
    print('entire exact rational highest vector matched',len(A),'coordinates',flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    q=p.add_subparsers(dest='act',required=True)
    a=q.add_parser('stage');a.add_argument('plan',type=Path);a.add_argument('out',type=Path)
    a=q.add_parser('lift');a.add_argument('root',type=Path);a.add_argument('den',type=int);a.add_argument('out',type=Path)
    a=q.add_parser('compare');a.add_argument('cpu',type=Path);a.add_argument('lift',type=Path)
    a=vars(p.parse_args());globals()[a.pop('act')](**a)
