#!/usr/bin/env python3
"""Recover polynomial degree-two invariants at an orbit point and test the actual d2 image."""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
import json

import certify_quartic_pure_spinor_raw_n8_orbit_separation as p

DIM2=(6,8,2)


def polynomial_values(labels,live,w):
    stab=[p.separating(live,2,b,w,True) for b in range(3)]
    start=[]
    for coords,mat in stab:
        _,k=p.exact_kernel(mat,len(coords))
        start.append([{coords[i]:v for i,v in enumerate(j) if v} for j in k])
    assert [len(s) for s in start]==[31,21,5]
    roots=[m for m in labels if not p.multi(m,m)]
    assert len(roots)==32
    equations=[{}, {}, {}]
    logs=[]
    # Fixed root matrices are cheap; two-sided moving roots are unnecessary here.
    for n,m in enumerate(roots):
        cols=[{i:v for (i,k),v in m.items() if j==k} for j in range(16)]
        spin=[p.cl.pc.spinlift(cols,u) for u in range(256)]
        assert all(F(2*c).denominator==1 for a in spin for c in a.values())
        @lru_cache(None)
        def spinact(u):return tuple((i,int(2*c)) for i,c in spin[u].items())
        @lru_cache(None)
        def ract(q):return tuple((k,2*v) for k,v in p.vec_exterior(q,cols).items())
        def action(vec):
            out=defaultdict(int)
            for (u,q),v in vec.items():
                for j,c in spinact(u):out[j,q]+=c*v
                for j,c in ract(q):out[u,j]+=c*v
            return p.cl.pc.clean(out)
        la=dict(p.LAM)
        moves=[]
        for shift in (16,0):
            mv=[sum(c*la.get(j+shift,0) for (k,j),c in m.items() if k==i) for i in range(16)]
            moves.append(any(mv))
        for b,enc in enumerate(start):
            deg=(2-b)*moves[0]+b*moves[1]
            res=defaultdict(dict)
            for j,z in enumerate(enc):
                for _ in range(deg+1):z=action(z)
                for k,t in z.items():res[k][j]=t
            for key,row in res.items():equations[b][(n,key)]=row
        ks=[p.exact_kernel(e,len(v)) for e,v in zip(equations,start)]
        dims=[len(k) for _,k in ks]
        logs.append(dims)
        assert all(a>=b for a,b in zip(dims,DIM2))
        if tuple(dims)==DIM2:break
    assert tuple(dims)==DIM2
    values=[]
    for b,((_,ker),src) in enumerate(zip(ks,start)):
        for k in ker:
            z={}
            for c,v in zip(k,src):
                p.cl.pc.sparse_add(z,v,c)
            values.append({(b,u,m):c for (u,m),c in z.items()})
    return values,logs


def differential(vec):
    out=defaultdict(F)
    for (b,u,m),c in vec.items():
        for j,l in p.LAM:
            if j>=16:
                for v,s in p.cl.pc.g(j-16,u).items():out[b,v,m]+=l*c*s
            elif j not in m:
                q=(j,)+m
                out[b+1,u,tuple(sorted(q))]+=l*c*p.cl.pc.sign(q)*(-1)**u.bit_count()
    return p.cl.pc.clean(out)


class Field(p.g.Generic):
    def __init__(self):
        super().__init__()
        self.memo=[{},{}]
        self.probe=p.cl.gram.Probe(p.LAM,(),self.tbl)

    @lru_cache(None)
    def coord(self,b,u,m):
        if b>2:return F(0)
        ps=self.ps;ty='field'+str(u);ps.rows[ty]={u:1}
        cov=[defaultdict(F),defaultdict(F)]
        for word in combinations(range(16),2-b):
            ps.accumulate(cov,ty,((),word),None,5+b,m,1,len(word)==2)
        a=dict(cov[0]);p.cl.pc.sparse_add(a,cov[1])
        out=sum(mul*sum(c*p.cl.qcoef(mem,key,self.probe,self.g[gi]) for key,c in a.items())
                for gi,mul,mem in zip((1,2),(1680,51),self.memo))
        for c,t in zip((676,1260),self.channels):
            v=t.on_point(p.LAM)[0]
            out+=c*sum(v.get(k,0)*z for k,z in a.items())
        if b==0:
            aa=tuple((i-16,c) for i,c in p.LAM if i>=16)
            x=p.g.cube_p(aa,ps.paired)
            for j,k,c in ((0,1,-103219200),(1,0,-107520),(1,1,-107520)):
                out+=c*p.cl.m4.wedge(x[j],ps.octads(ty,())[k]).get(m,0)
        return F(out)

    def d_coord(self,b,u,m):
        out=F(0)
        for j,c in p.LAM:
            if j>=16:
                h=j-16;k=h if h<8 else 15-h
                a=u^(1<<k)
                out+=c*p.cl.pc.g(h,a).get(u,0)*self.coord(b,a,m)
            elif j in m and b:
                q=tuple(k for k in m if k!=j)
                out+=c*p.cl.pc.sign((j,)+q)*(-1)**u.bit_count()*self.coord(b-1,u,q)
        return out


def main():
    assert p.cl.rows_digest(p.g.PENCIL)==p.g.PENCIL_SHA
    labels=p.lie_group();ker=p.stab(labels,p.cl.gram.load_gamma())
    live=p.action_matrices(labels,ker)
    _,w,*_=p.cl.pc.active_data()
    values,logs=polynomial_values(labels,live,w)
    ys=[differential(v) for v in values]
    assert all(not differential(v) for v in ys)
    probes=[(b,u,m) for b in range(4)
            for u,m in p.separating(live,3,b,w)['complete_coordinate_probes']]
    G=Field()
    data=[]
    for key in probes:
        value=G.coord(*key)
        row=[v.get(key,0) for v in ys]
        data.append([*row,value])
    # Cross-check d3 on every degree-four separating coordinate using the direct field.
    assert all(not G.d_coord(b,u,m) for b in range(4) for u,m in
               p.separating(live,4,b,w)['complete_coordinate_probes'])
    r,_=p.exact_kernel({i:dict(enumerate(a[:-1])) for i,a in enumerate(data)},16)
    r2,k2=p.exact_kernel({i:dict(enumerate(a)) for i,a in enumerate(data)},17)
    assert r==12 and r2 in (12,13)
    witness=next((z for z in k2 if z[-1]),None)
    primitive=[-F(x,witness[-1]) for x in witness[:-1]] if witness is not None else None
    if primitive is not None:
        assert all(sum(c*x for c,x in zip(primitive,row[:-1]))==row[-1] for row in data)
    proof=dict(schema='raw-n8-orbit-actual-d2-comparison-v1',pure_point=p.LAM,
               pencil_sha256=p.g.PENCIL_SHA,
               polynomial_degree_two_dimensions=DIM2,
               nullspace_dimensions_after_each_root=logs,
               probes=probes,exact_image_and_field_rows=[[str(x) for x in row] for row in data],
               exact_d2_rank=r,adjoined_field_rank=r2,
               exactness_witness=witness,
               gauge_primitive_coefficients=None if primitive is None else list(map(str,primitive)),
               gauge_evaluation_basis=[
                   [[b,u,m,str(c)] for (b,u,m),c in sorted(vec.items())] for vec in values],
               closure_crosschecked_on_direct_field=True)
    print(json.dumps(proof,separators=(',',':')))


if __name__=='__main__':
    main()
