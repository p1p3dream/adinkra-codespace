#!/usr/bin/env python3
"""One-gauge simultaneous 85 chart: eliminate parity, certify low coefficient blocks."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path
from time import monotonic
import json

import p05_full32_cartan_85_correction_screen as S
import p05_full32_cartan_pinned_theta_eigenlifts as EV
W,L,B,ct,cl,M=S.W,S.L,S.B,S.ct,S.cl,S.C.M
C=S.C
P=S.P
put,accum=S.put,S.accum
chars=S.chars
CAP=15_000_000

def icoeff(n,r,t=None):
    if not 0<=n-r<=16:
        return 0
    if t is None:
        t=chars.tensor(chars.spin,chars.power(chars.U,min(n-r,16-n+r),True))
    d=min(r,3-r)
    return chars.sing(chars.grav(3,r),t)-sum((-1)**j*chars.mult(
       chars.tensor(t,chars.symV(d-j)),tuple(3+2*(i<j) for i in range(4)))
       for j in range(d+1))

def parity_profile():
    d={(n,r):icoeff(n,r) for n in range(1,20,2) for r in range(4)}
    product_trace=Counter()
    ext_trace=Counter()
    for st in product((0,1),repeat=8):
        mask=tuple(i if s==0 else 15-i for i,s in enumerate(st))
        m=sum(1<<i for i in mask)
        t,c=EV.signed_complement(m)
        assert t==m
        ext_trace[chars.enc(cl.sum_weight(mask))]+=c
    for u in range(256):
        wt=tuple(-a for a in L.weights[u])
        product_trace[chars.enc(wt)]+=(-1)**u.bit_count()
    zz=chars.tensor(product_trace,ext_trace)
    half=[]
    low=0
    for r in range(4):
        for n in range(1,20,2):
            m=16+2*r-n
            dim=d[n,r]
            if not dim or n>m:
                continue
            assert dim==d[m,r]
            if n==m:
                tr=icoeff(n,r,zz)
                assert (dim+tr)%2==0 and abs(tr)<=dim
                k=(dim+tr)//2
            else:
                tr=None
                k=dim if n>=5 else 0
            low+=k
            half.append(dict(bidegree=r,count=n,partner=m,ambient_dim=dim,
                             self_plus_trace=tr,regular_free_dim=k))
    return half,low

def poles():
    # Decode the existing scalar relative pair once, retaining the two
    # negative orders of the genuine generic ideal parameter.
    assert sha256(ct.ARCHIVE.read_bytes()).hexdigest()==ct.ARCHIVE_SHA
    a=json.loads(ct.ARCHIVE.read_bytes())
    s,hs=W.memberfile('lorentz_scalar_parameter_order_two',W.SIG)
    A=[{(r,u,tuple(m)):F(c) for r,u,m,c in v} for v in a['gauge_evaluation_basis']]
    n,K=cl.exact_kernel(B.matrix([L.spec(2,v) for v in A]),16)
    assert (n,len(K))==(10,6)
    p3=[ct.diff(L.lin(c,A),ct.OLD_POINT) for c in K]
    A1=[z for r,d in enumerate((2,1)) for z in W.count_one(r,d)]
    A1b=[L.spec(2,v) for v in A1]
    n,V=cl.exact_kernel(B.matrix(A1b),len(A1))
    assert (n,len(V))==(2,1)
    eta=L.lin(V[0],A1)
    s0={(r,u,tuple(m)):F(v) for (r,u,m),v in s['evaluated_sigma']}
    ss=L.lin(L.solve(A1b,s0),A1)
    assert L.spec(2,ss)==s0 and not ct.diff(s0,ct.POINT)
    us=L.lin(list(map(F,s['first_order_coefficients'])),A)
    p1=[ct.diff(ss,ct.OLD_POINT),ct.diff(eta,ct.OLD_POINT)]+[{} for _ in range(6)]
    t1=L.lin([1,1],[W.normal(ss),ct.diff(us,ct.OLD_POINT)])
    p3=[t1,W.normal(eta),*p3]
    assert all(not L.spec(3,v) for v in p1+p3)
    return p1,p3,hs

class Reader(C.Read):
    def __init__(self,nodes,bank):
        super().__init__(nodes,CAP,{},None,None,None)
        self.bank=bank
        self.num=len(bank)
    @__import__('functools').lru_cache(maxsize=64_000)
    def rsite(self,j,u,m,r):
        src,k=self.nodes[j]
        if src is None:
            assert r==k[0]
            if tuple(a-b for a,b in zip(cl.sum_weight(m),L.weights[u]))!=k[1]:
                return (F(0),)*self.num
            return tuple(v.get((r,u,m),F(0)) for v in self.bank)
        a=self.trans[k][u]
        b=B.exterior(m,self.ext[k])
        self.inc(len(a)+len(b))
        z=[F(0)]*self.num
        for v,c in a.items():
            for i,x in enumerate(self.rsite(src,v,m,r)):
                if x:
                    z[i]+=c*x
        for n,c in b.items():
            for i,x in enumerate(self.rsite(src,u,n,r)):
                if x:
                    z[i]+=c*x
        return tuple(z)
    def ev(self,v,u,m,r):
        out=[F(0)]*self.num
        self.stage=('pole-row',u,m,r)
        self.inc(len(v))
        for j,w in v.items():
            for i,x in enumerate(self.rsite(j,u,m,r)):
                if x:
                    out[i]+=w*x
        return out

def rows(con,n,r0=None):
    for k,((r,w),v) in con.items():
        if r0 is not None and r!=r0:
            continue
        if not 0<=n-r<=16:
            continue
        ex=cl.radical_masks(16-n+r)
        for u in range(256):
            if u.bit_count()%2!=(3-(16-n+r))%2:
                continue
            for m in ex.get(tuple(a+b for a,b in zip(w,L.weights[u])),()):
                yield k,u,m,r,v

def pivot_save(records,E,row,k):
    tag=len(records)
    if E.insert({i:c for i,c in enumerate(row) if c},tag) is None:
        records.append((k,[str(x) for x in row]))

def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    a=ap.parse_args()
    assert not a.out.exists()
    ts=monotonic()
    part,n=parity_profile()
    p1,p3,hs=poles()
    f=M.Coefficients()
    cw,nn,ec=W.orbit(f)
    con=W.target_rows(f,cw,ec)
    R1,R3=Reader(nn,p1),Reader(nn,p3)
    E2,E1=M.Echelon(),M.Echelon()
    low,hi=[],[]
    count2=count1=0
    cert=dict(schema='p05-cartan-85-one-gauge-graded-partial-system-v1',
              reflected_blocks=part,remaining_regular_raw_plus_coordinates=n,
              negative_ideal_gauge_coordinate_count=7,relative_scalar_count=1,
              after_exact_parity_and_regular_gauge_removal_upper=n+8,
              relative_scalar_parameter_receipt=hs,negative_column_order=['relative scalar','eta1',*[f'eta3[{i}]' for i in range(6)]],
              physical_b_equals_minus_word_6=True,minus_two_pole_rows=[],minus_one_pole_rows=[],
              genuine_membership_not_decided=True,normal_target_not_reprobed=True,no_85_decision_claim=True)
    try:
        for k,u,m,r,v in rows(con[1],1):
            count2+=1
            pivot_save(low,E2,R1.ev(v,u,m,r),(k,u,m))
        assert not low
        for k,u,m,r,v in rows(con[1],3):
            count1+=1
            x=R3.ev(v,u,m,r)
            if k in con[6]:
                ((rr,w),ev)=con[6][k]
                if rr==r-2:
                    y=R1.ev(ev,u,m,rr)
                    # W.target_rows uses +word 6/2; physical b=-word 6.
                    x=[a-2*b for a,b in zip(x,y)]
            pivot_save(hi,E1,x,(k,u,m))
        matrix={i:{j:F(v) for j,v in enumerate(r) if F(v)} for i,(k,r) in enumerate(hi)}
        nr,N=cl.exact_kernel(matrix,8)
        assert nr==len(hi)
        cert.update(completed_pole_chart=True,exact_negative_parameter_kernel=N,pole_rank=nr,
                    after_exact_negative_pole_constraints_upper=n+len(N),
                    relative_slot_survives_on_pole_kernel=any(v[0] for v in N))
    except C.Stop as e:
        cert['blocker']=e.args[0]
    cert.update(minus_two_pole_rows=low,minus_one_pole_rows=hi,
                raw_order_minus_two_row_reads=count2,raw_order_minus_one_row_reads=count1,
                work=R1.work+R3.work,elapsed=monotonic()-ts,
                first_remaining_contraction='order zero: i_k x_count5 minus i_b t1, with positive reflected tail retained',
                first_remaining_target='full A D on homogeneous admissible kernel, against literal Ay')
    assert cert['work']<=CAP
    a.out.write_text(json.dumps(cert,sort_keys=True,indent=2)+'\n')

if __name__=='__main__':
    main()
