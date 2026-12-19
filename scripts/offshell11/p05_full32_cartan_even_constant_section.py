#!/usr/bin/env python3
"""Literal one-row pinned normal jet with the constant transverse section."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
from time import monotonic
import json
import resource

import p05_full32_cartan_pinned_wave_membership as W
import p05_full32_cartan_even_quadratic_gate as E

M=W.M
L=W.L
B=W.B
cl=W.cl
ct=W.ct
put,accum=M.put,M.accum
P=E.P
STENCIL='f575ef93d267ca87f78545c6a1843ace5a4f74b5c22fa26dcc50ca52c0cf489c'
CAP=15_000_000
LIVE=2_000_000

def stored_wave():
    # Decode the SAME archived gauge labels and wave coordinates. Do not
    # replay the 8512-row membership panel, relative poles, or a gauge fit.
    assert sha256(ct.ARCHIVE.read_bytes()).hexdigest()==ct.ARCHIVE_SHA
    assert sha256(L.FIXED.read_bytes()).hexdigest()==L.FIXED_SHA
    a=json.loads(ct.ARCHIVE.read_bytes())
    wave=json.loads(L.FIXED.read_bytes())['reconstruction']['reference_field']
    b,hb=W.memberfile('literal_radical_class',W.RAD)
    c=E.hash_check('p05_full32_cartan_pinned_wave_membership_audit-20261204.json',E.WAVE)
    old=ct.OLD_POINT
    A=[{(r,u,tuple(m)):F(x) for r,u,m,x in v} for v in a['gauge_evaluation_basis']]
    Xs=[L.clean_x(x) for r in range(4) for x in L.coeff_eq(3,r,False)]
    keys=[(r,u,tuple(m)) for r,u,m in a['probes']]
    X=L.lin(L.solve(Xs,{k:F(v) for k,v in zip(keys,wave) if F(v)},keys),Xs)
    assert {k:X.get(k,0) for k in keys}=={k:F(v) for k,v in zip(keys,wave)}
    # Deterministic inverse labeling of the six saved kernel-basis IDs.
    Ab=[L.spec(2,v) for v in A]
    rank,label=cl.exact_kernel(B.matrix(Ab),len(A))
    assert rank==10 and len(label)==6
    u=list(map(F,b['b_coefficients_in_transported_archived_gauge_basis']))
    for d,v in zip(map(F,c['gauge_only_coefficients']),label):
        if d:
            u=[x+d*y for x,y in zip(u,v)]
    K=L.lin([1,-1],[X,ct.diff(L.lin(u,A),old)])
    assert K and not L.spec(3,K) and not ct.diff(K,old)
    return K,dict(physical_archive=L.FIXED_SHA,cartan_primitive=hb,
                  combined_known_gauge_labels_in_archive=list(map(str,u)),
                  sealed_kernel_coordinate_receipt=E.WAVE,old_point_support=len(K),
                  old_point_sha256=M.hash_obj(M.packed(K)))

T=(0,2,3,4,5,7,8,9,10)
def section(f,w):
    # The physical momentum derivative is b=-word 6, so g(k,b)=-2.
    # Extend the section off ker i_k by transverse gamma-trace projection.
    # On the actual w this extension does nothing to u=i_b w.
    u={k:v for k,v in f.contract(w,6,F(-1)).items() if k[0] in T}
    s=f.spin_trace(u)
    for a in T:
        for j,c in s.items():
            for i,d in f.gamma(M.gram.ETA[a],j):
                put(u,(a,i),-c*d/F(9*f.m[a]))
    assert not f.spin_trace(u)
    v={}
    for (a,j),c in u.items():
        for i,d in f.gamma(6,j):
            put(v,(a,i),-c*d)
    assert not f.spin_trace(v)
    h={}
    for (a,j),c in u.items():
        if a<6:
            put(h,(a,6,j),-c/2)
        else:
            put(h,(6,a,j),c/2)
    for (a,j),c in v.items():
        for t in T:
            if t!=a:
                for i,d in f.gamma(M.gram.ETA[t],j):
                    put(h,(min(t,a),max(t,a),i),
                        c*d*(1 if t<a else -1)/F(14*f.m[t]))
    assert not f.trace(h) and f.contract(h,1)==u and not f.contract(h,6,F(-1))
    if not f.contract(w,1):
        assert f.contract(w,6,F(-1))==u
    return h

def coeff_rows(f):
    wq,hq={},{}
    hashes=[]
    for a,b in f.pairs:
        for j in range(32):
            k=(a,b,j)
            w=f.project({k:F(1)})
            h=section(f,w)
            cols=(f.polynomial(w),f.polynomial(h))
            for t,q in zip((wq,hq),cols):
                for l,c in q.items():
                    t.setdefault(l,{})[k]=c
            hashes.append((k,M.packed(h)))
    return wq,hq,M.hash_obj(hashes)

class Stop(Exception):
    pass

class Read:
    def __init__(self,nodes,charges,bank,cw,orb,rows):
        self.nodes=nodes
        self.charges=charges
        self.bank=bank
        self.cw=cw
        self.orb=orb
        self.rows=rows
        self.trans=[cl.pc.transpose([dict(x) for x in g]) for g in W.SP]
        self.ext=[cl.pc.transpose(s) for s in W.MAP]
        self.work=0
        self.stage=None
    def inc(self,n):
        if self.work+n>CAP:
            raise Stop((self.stage,self.work,n,CAP))
        self.work+=n
    @lru_cache(maxsize=64_000)
    def inner(self,j,u,m,r):
        p,k=self.nodes[j]
        if p is None:
            assert r==k[0]
            if tuple(a-b for a,b in zip(cl.sum_weight(m),L.weights[u]))!=k[1]:
                return F(0)
            return self.bank.get((r,u,m),F(0))
        t=self.trans[k][u]
        e=B.exterior(m,self.ext[k])
        self.inc(len(t)+len(e))
        return sum((x*self.inner(p,v,m,r) for v,x in t.items()),F(0))+sum(
                (x*self.inner(p,u,n,r) for n,x in e.items()),F(0))
    @lru_cache(None)
    def decode(self,which,cubic):
        z=self.rows[which].get(cubic,{})
        levels=defaultdict(dict)
        for k,x in z.items():
            levels[self.cw[k]][k]=x
        return [(rk,wk,self.orb.read(y)) for (rk,wk),y in levels.items()]
    @lru_cache(maxsize=32_000)
    def read(self,which,cubic,u,m):
        self.stage=(which,cubic,u,m)
        t=tuple(a-b for a,b in zip(cl.sum_weight(m),L.weights[u]))
        total=F(0)
        for r,k,v in self.decode(which,cubic):
            if k!=t:
                continue
            self.inc(len(v))
            total+=sum((x*self.inner(j,u,m,r) for j,x in v.items()),F(0))
        return total
    @lru_cache(maxsize=16_000)
    def d_coord(self,which,der,lam,u,m):
        a=F(0)
        for i in sorted(set(lam)):
            j=lam.index(i)
            t=lam[:j]+lam[j+1:]
            for p,v,n,c in E.r_pre(i,u,m):
                if p==der:
                    self.inc(1)
                    a+=c*self.read(which,t,v,mask_word(n))
        return a
    def y(self,n,lam,u,m):
        if n==1:
            return -self.d_coord(1,1,lam,u,m)
        assert n==0
        return self.d_coord(0,1,lam,u,m)-self.d_coord(1,0,lam,u,m)

@lru_cache(maxsize=65536)
def mask_word(n):
    return tuple(i for i in range(16) if n>>i&1)

def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    a=ap.parse_args()
    assert not a.out.exists()
    t=monotonic()
    v=E.hash_check('p05_full32_cartan_even_quadratic_gate-20261204.json',STENCIL)
    rows=v['operator_preflight']['constant_output_literal_stencil']
    assert len(rows)==533
    w,binding=stored_wave()
    f=M.Coefficients()
    wq,hq,sec=coeff_rows(f)
    cw,nodes,orb=W.orbit(f)
    R=Read(nodes,CAP,w,cw,orb,(wq,hq))
    doc=dict(schema='p05-cartan-even-constant-section-stencil-v1',physical_source=binding,
             stencil_sha256=STENCIL,constant_section_hash=sec,coefficient_controls=1760,
             verified_transposed_clifford_section='trace h=0, i_k h=u, i_b h=0 on all columns',
             b='-word 6',k_dot_b=-2,normal_section_degree=0,
             no_prior_membership_or_gauge_panel_replayed=True,no_metric_contraction=True)
    try:
        constant=F(0)
        pole=F(0)
        saved=[]
        for (n,lam,u,m),c in rows:
            c=F(c)
            d=R.y(n,tuple(lam),u,m)
            neg=R.y(0,tuple(lam),u,m) if n==1 else F(0)
            constant+=d*c
            pole+=neg*c
            saved.append(((n,lam,u,m),str(c),str(d),str(neg)))

        # Cross-check an independent ordinary field and normal evaluation at
        # the original pure point, summing the decoded polynomial coefficients.
        pt=tuple(i for i,d in ct.OLD_POINT)
        wsite=next((k for k in sorted(w) if w[k]),None)
        rr,uu,mm=wsite
        vv=[a for a in __import__('itertools').combinations_with_replacement(pt,3)
            if sum(i<16 for i in a)==rr]
        test=sum((R.read(0,lam,uu,mm) for lam in vv),F(0))
        assert test==w[wsite]
        norm=W.normal(w)
        nsite=next((k for k in sorted(norm) if norm[k]),None)
        rr,u,mw=nsite
        vv=[a for a in __import__('itertools').combinations_with_replacement(pt,4)
            if sum(i<16 for i in a)==rr]
        ma=sum(1<<i for i in mw)
        test_normal=sum((R.d_coord(0,1,lam,u,ma) for lam in vv),F(0))
        assert test_normal==norm[nsite]
        doc.update(constant_coefficient=str(constant),laurent_minus_one_coefficient=str(pole),
                   queried_entries=saved,queried_nonzeros=sum(F(y)!=0 for _,_,y,_ in saved),
                   pole_nonzeros=sum(F(y)!=0 for _,_,_,y in saved),
                   direct_old_point_field_crosscheck=(wsite,str(test)),
                   direct_old_point_normal_crosscheck=(nsite,str(test_normal)),
                   negative_orders_below_minus_one_absent_by_stencil=True)
    except Stop as e:
        doc['blocker']=e.args[0]
    doc.update(work=R.work,work_cap=CAP,elapsed_seconds=monotonic()-t,
               peak_rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
               root_site_cache=R.inner.cache_info()._asdict())
    a.out.write_text(json.dumps(doc,sort_keys=True,indent=2)+'\n')

if __name__=='__main__':
    main()
