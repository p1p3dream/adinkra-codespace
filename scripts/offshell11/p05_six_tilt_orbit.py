"""Exact minimal physical charge orbit of the transported six and conjugate six."""
from itertools import combinations
from math import gcd
from scipy.sparse import csr_matrix
import sympy as s
import numpy as np
import json
from hashlib import sha256
from p05_six_hyper_slice import ROOT,bound,sparse,join

# Fraction-free echelon spans. Python integers, not finite-field or floating ranks.
class Span:
    def __init__(self): self.p={}
    def reduce(self,w):
        v=dict(w)
        for k,row in sorted(self.p.items()):
            if k not in v:continue
            a,b=v[k],row[k]
            v={i:b*v.get(i,0)-a*row.get(i,0) for i in v.keys()|row.keys()}
            v={i:z for i,z in v.items() if z}
            if v:
                d=gcd(*v.values());v={i:z//d for i,z in v.items()}
        return v
    def add(self,v):
        r=self.reduce(v)
        if not r:return
        self.p[min(r)]=r
def cw(a):
    return {i:int(z) for i,z in enumerate(a) if z}
def action(m,v):
    # Small signed coefficients; enforce an integer-overflow bound before multiplication.
    assert max(map(abs,v.values()),default=0)*max(abs(m.data),default=0)*128 < 2**55
    w=np.zeros(128,dtype=np.int64)
    for i,z in v.items():w[i]=z
    return cw(m@w)
def first_plane(abs_weight=None):
    f=ROOT/'results/physical_null_susy_closure_v1/device_report.json.bin'
    blob=f.read_bytes()
    assert sha256(blob).hexdigest()=='69891cf1e52815a03b0140617985204440de16c8b6acbf8e1d6a9b8b774482a6' and blob[:8]==b'NULLSUS1'
    # NULLSUS1 stores BF and 6*FB. A nonzero rescaling does not change either
    # parity span or its stability. Do not use these arrays unscaled for brackets.
    maps=np.frombuffer(blob,dtype='<i4',offset=8,count=2*32*128*128).reshape(2,32,128,128)
    g=list(map(sparse,np.frombuffer(bound('H1760MJ1').read_bytes(),dtype='i1',count=11*1024,offset=16392).reshape(11,32,32)))
    jj=[g[i]*g[i+1] for i in (5,7,9)]
    E=join((jj[0]-jj[1]).col_join(jj[1]-jj[2]).nullspace())
    gram=-g[0]*(g[0]+g[1]);rot=g[1]*g[7]
    # R inverse on charges, omitting normalization common to all charges.
    # Both spatial rotation and energy scaling are invertible at a real tilt.
    assert rot.T*gram+gram*rot==2*(-g[0])*g[7]
    ops=[]
    for labels in (E,rot*E):
        for l in range(8):
            q=labels[:,l]
            pair=[csr_matrix(sum(int(w)*m[i] for (i,_),w in q.todok().items()).astype('int64')) for m in maps]
            if (gram*q).is_zero_matrix:
                assert not any(m.nnz for m in pair)
            else:
                ops.append(pair)
    assert len(ops)==8
    # Active transported generators are four old and four new ones (up to t).
    assert all((gram*(rot*E)[:,k]).is_zero_matrix==(k<4) for k in range(8))
    metric=[(i,i) for i in range(2,10)]+list(combinations(range(2,11),2))
    triple=list(combinations(range(2,11),3)); zs=[]
    for i in (5,7,9):
        z=s.zeros(11,1);z[i]=1;z[i+1]=s.I;zs.append(z)
    def form(i,j):
        v=join([zs[i],zs[(j+1)%3].conjugate(),zs[(j+2)%3].conjugate()])
        return s.Matrix([v[list(a),:].det() for a in triple])
    even=Span();odd=Span()
    for i in range(3):
        for j in range(i,3):
            if abs_weight is not None and abs((1,0,-1)[i]+(1,0,-1)[j])!=abs_weight:continue
            h=zs[i]*zs[j].T+zs[j]*zs[i].T
            a=form(i,j)+form(j,i)
            for v in ([h[a,b] for a,b in metric]+[0]*84,[0]*44+list(a)):
                for part in (s.re,s.im):even.add(cw(list(map(part,v))))
    initial=len(even.p)
    assert initial==(24 if abs_weight is None else 8)
    hist=[]
    for n,(bf,fb) in enumerate(ops):
        B0=list(even.p.values());F0=list(odd.p.values())
        for w in B0:odd.add(action(fb,w))
        for w in F0:even.add(action(bf,w))
        hist.append([len(even.p),len(odd.p)])
    # Explicit stability certifies the upper bound; span construction the lower.
    for bf,fb in ops:
        for w in even.p.values():assert not odd.reduce(action(fb,w))
        for w in odd.p.values():assert not even.reduce(action(bf,w))
    assert hist[3]==[initial,initial]
    if abs_weight is not None:return even,odd,hist,g
    # Project onto the two known ordinary bosonic channels; these ranks need
    # not add to the orbit dimension if metric and three-form are correlated.
    parts=[]
    for filt in (lambda k:k<44,lambda k:k>=44):
        ss=Span()
        for w in even.p.values():ss.add({k:z for k,z in w.items() if filt(k)})
        parts.append(len(ss.p))
    # One common space in this rotation trivialization, not the intersection or
    # an assertion that two different momenta act in one physical fibre.
    first=[len(even.p),len(odd.p)]
    for axis in (5,9):
        extra=g[1]*g[axis]*E
        for k in range(8):
            if (gram*extra[:,k]).is_zero_matrix:continue
            pair=[csr_matrix(sum(int(w)*m[i] for (i,_),w in extra[:,k].todok().items()).astype('int64')) for m in maps]
            b0=list(even.p.values());f0=list(odd.p.values())
            for w in b0:odd.add(action(pair[1],w))
            for w in f0:even.add(action(pair[0],w))
        if axis==5:second=[len(even.p),len(odd.p)]
    assert [len(even.p),len(odd.p)]==[128,128]
    print(json.dumps(dict(schema='p05-fixed-tilt-physical-orbit-v1',physical_payload_sha256=sha256(blob).hexdigest(),
        normalization='BF and 6*FB used only for spans; not physical bracket coefficients',
        tilt_domain='real nonzero t',
        seed='rotation-transported six and conjugate six, both scalar channels',
        active_charge_order='first four E then last four Gamma1 Gamma7 E; nonzero scalar factors suppressed',
        parity_dimensions_after_successive_generators=hist,closed_orbit=first,successive_common_plane_spans={'7':first,'7,5':second,'7,5,9':[len(even.p),len(odd.p)]},
        metric_form_projection_ranks=parts,scope='physical null quotient on the single tilt plane; not an off-shell module'),indent=2))
if __name__=='__main__':first_plane()
