#!/usr/bin/env python3
"""One necessary 85 saturation row on an enlarged gravitational lattice."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from contextlib import redirect_stdout
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from io import StringIO
from itertools import combinations_with_replacement
from pathlib import Path
import json
from time import monotonic
import resource

import p05_full32_cartan_even_constant_section as C
import p05_full32_cartan_even_quadratic_gate as E
with redirect_stdout(StringIO()):
    import p05_full32_cartan_compact_panel as chars

L,W,B,cl,ct=C.L,C.W,C.B,C.cl,C.ct
put,accum=C.put,C.accum
P=E.P
CAP=15_000_000
JET='a89a5547244f3ecd899156bbb4d6a5b52b25b96890a4b0815a7a43d3934d00b1'


class Bound(Exception):
    pass


class Meter:
    def __init__(self):
        self.work=0
        self.stage=None
    def inc(self,n=1):
        if self.work+n>CAP:
            raise Bound((self.stage,self.work,n,CAP))
        self.work+=n


def tangent():
    p=dict(ct.OLD_POINT)
    gs=L.gs
    full=[{(i+r,j+r):v for (i,j),v in s.items() for r in (0,16)} for s in gs]
    full+=[{(i,i):1 for i in range(16,32)},{(i,i):1 for i in range(16)}]
    e=C.M.Echelon()
    for j,a in enumerate(full):
        e.insert(act_vec(a,p),j)
    assert len(e.rows)==23
    return p,full,e


def act_vec(a,v):
    s={}
    for (i,j),x in a.items():
        if j in v:
            put(s,i,x*v[j])
    return s


def combine(vs,x):
    a={}
    for j,c in x.items():
        accum(a,c,vs[j])
    return a


def ops(meter):
    p,full,tang=tangent()
    src,pp=E.matrix()
    assert pp==1
    groups=[]
    for a,b,v,t,n in src:
        if b!=9:
            continue
        X=[]
        for k in (0,1):
            # Actual contragredient polynomial action: -A on the point.
            mat={(i,j):-x for r,i,j,x in v if r==k}
            vec=act_vec(mat,p)
            x=tang.read(vec)
            matc=combine(full,x)
            assert act_vec(matc,p)==vec
            X.append((mat,vec,x,matc))
        rad={}
        for (q,i,j),v in t.items():
            rad.setdefault(q,[]).append((i,j,v))
        groups.append((a,n,X,rad))
    def pack(mat):
        return tuple(sorted(mat.items()))

    @lru_cache(maxsize=6000)
    def th(c,u,m,r):
        # Transpose the ordinary compact or boost-scaling theta action at OLD.
        # Spin and exterior Cl_16 multiplicity conventions are those of L.ac.
        M=combine(L.gs,{i:x for i,x in c if i<36})
        cols=[{} for _ in range(16)]
        for (i,j),x in M.items():
            cols[j][i]=x
        z={}
        for v in range(256):
            d=cl.pc.spinlift(cols,v).get(u,0)
            if d:
                put(z,(v,m),d)
        ct=cl.pc.transpose(cols)
        for n,x in B.exterior(C.mask_word(m),ct).items():
            put(z,(u,sum(1<<j for j in n)),x)
        w=dict(c)
        put(z,(u,m),(4-r)*w.get(36,0)+r*w.get(37,0))
        meter.inc(len(z))
        return z
    @lru_cache(maxsize=6000)
    def rt(a,k,u,m):
        group=groups[a]
        out={}
        for q,v in group[3].items():
            for i,j,z in v:
                for s0,x,t,c in E.r_pre(i,u,m):
                    for s1,y,l,d in E.r_pre(j,x,t):
                        if q+s0+s1==k:
                            put(out,(y,l),z*c*d)
                        meter.inc()
        return out

    def composition(out,a,left,right,scalar):
        for x,c in left.items():
            v=right(*x)
            meter.inc(len(v))
            accum(out,scalar*c,v)

    def square_piece(a,p,q,u,m,r):
        _,_,X,_=groups[a]
        Um,uv,Uc,umat=X[p]
        Vm,vv,Vc,vmat=X[q]
        # F'' on the two tangent vectors cancels under changing to the
        # compact matches at the point. The remaining first derivative
        # is (V - Vcompact) * U(point).
        d=act_vec(Vm,uv)
        accum(d,-1,act_vec(vmat,uv))
        Xc=tang.read(d)
        assert act_vec(combine(full,Xc),dict(ct.OLD_POINT))==d
        result={}
        U,V=pack(Uc),pack(Vc)
        # S_U S_V on a compact-equivariant value is Theta(V) Theta(U).
        composition(result,a,th(V,u,m,r),lambda v,n:th(U,v,n,r),1)
        accum(result,1,th(pack(Xc),u,m,r))
        composition(result,a,rt(a,q,u,m),lambda v,n:th(U,v,n,r),1)
        composition(result,a,th(V,u,m,r),lambda v,n:rt(a,p,v,n),1)
        composition(result,a,rt(a,p,u,m),lambda v,n:rt(a,q,v,n),1)
        return result

    # The same evaluation functional as the sealed representative read.
    # For constant output r=2 is automatic by the fixed total count (5)
    # and the selected dual mask of size 13. Sum ALL input bidegrees.
    u,m=1,65431
    f0,f1={},{}
    for r in range(5):
        put(f0,(r,u,m),-13)
        for a,n,_,_ in groups:
            for v,c in square_piece(a,0,0,u,m,r).items():
                put(f1,(r,*v),-4*c/n)
            for p,q in ((1,0),(0,1)):
                for v,c in square_piece(a,p,q,u,m,r).items():
                    put(f0,(r,*v),-4*c/n)
    # F0=d0*z0, F1=d1*z0+d0*z1. Read the one supplied row on the
    # regular enlarged arbitrary gravitational fields z0+delta*z1.
    def pre(F,der,output):
        for (r,u,m),c in F.items():
            for i,x in ct.OLD_POINT:
                for p,v,n,s in E.r_pre(i,u,m):
                    if p==der:
                        put(output,(r-int(i<16),v,n),x*s*c)
    z0,z1={},{}
    pre(f0,0,z0);pre(f1,1,z0);pre(f1,0,z1)
    def filter_count(a,count):
        return {k:v for k,v in a.items() if 0<=k[0]<=3 and
                k[0]+16-k[2].bit_count()==count and
                k[1].bit_count()%2==(3-k[2].bit_count())%2}
    return filter_count(z0,5),filter_count(z1,7),[len(f0),len(f1)]


def dim(n,r):
    return chars.sing(chars.grav(3,r),
        chars.tensor(chars.spin,chars.power(chars.U,min(n-r,16-n+r),True)))


def compact_values(n,r,meter):
    "Exact global gravitational compact basis at one count/bidegree."
    a=3-r
    nword=16-n+r
    ex=cl.radical_masks(nword)
    Wt={cl.sum_weight(x+y) for x in combinations_with_replacement((24,31),a)
                         for y in combinations_with_replacement((0,7),r)}
    basis=sorted({(u,m) for u in range(256) if u.bit_count()%2==(3-nword)%2
                  for w in Wt for m in ex.get(tuple(x+y for x,y in zip(w,L.weights[u])),())})
    # This sparse bound is checked before materializing all stabilizer equations.
    bound=0
    for rr,ss,sa,sr in L.acts:
        ext={m:B.exterior(m,rr) for u,m in basis}
        bound+=sum(len(ss[u])+len(ext[m])+bool(a*sa+r*sr) for u,m in basis)
    meter.inc(bound)
    rows=defaultdict(dict)
    for s,(rr,ss,sa,sr) in enumerate(L.acts):
        ext={m:B.exterior(m,rr) for u,m in basis}
        for i,(u,m) in enumerate(basis):
            for v,c in ss[u].items():
                put(rows[s,v,m],i,c)
            for v,c in ext[m].items():
                put(rows[s,u,v],i,2*c)
            put(rows[s,u,m],i,2*(a*sa+r*sr))
    good={k:v for k,v in rows.items() if v}
    free,mod=B.modular_kernel(len(basis),good)
    x=[{i:B.small_lift(c) for i,c in z.items()} for z in mod]
    if not all(not sum(c*v.get(j,0) for j,c in u.items()) for v in x for u in good.values()):
        raise Bound(dict(stage='exact-lift of enlarged stabilizer panel',graded_block=(n,r),
                         columns=len(basis),rows=len(good),modular_nullity=len(free)))
    expr=[{(u,m,None):v[i] for i,(u,m) in enumerate(basis) if i in v and v[i]} for v in x]
    for g,c in L.products:
        if len(expr)==dim(n,r):
            break
        da=any(sum(g.get((i,j),0) for j in (8,15)) for i in range(16))
        dr=any(sum(g.get((i,j),0) for j in (0,7)) for i in range(16))
        deg=a*da+r*dr
        if not deg:
            continue
        root=[]
        for v in expr:
            for _ in range(deg+1):
                z={}
                for (u,m,e),b in v.items():
                    y=tuple(L.ac(c,u,m,e))
                    meter.inc(len(y))
                    for k,x in y:
                        put(z,k,b*x)
                v=z
            root.append(v)
        _,kernel=cl.exact_kernel(B.matrix(root),len(expr))
        expr=[L.lin(v,expr) for v in kernel]
    assert len(expr)==dim(n,r),(n,r,len(expr),dim(n,r))
    return [{(r,u,sum(1<<j for j in m)):c for (u,m,_),c in v.items()}
            for v in expr],dict(count=n,bidegree=r,raw_weight_coordinates=len(basis),
                               actual_stabilizer_rows=len(good),dimension=len(expr))


def main():
    import argparse
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    a=ap.parse_args()
    assert not a.out.exists()
    t0=monotonic()
    p=E.hash_check('p05_full32_cartan_even_constant_section-20261204.json',JET)
    meter=Meter()
    doc=dict(schema='p05-cartan-85-enlarged-correction-row-v1',jet_receipt=JET,
             enlarged_counts={n:[dim(n,r) for r in range(4)] for n in (5,7)},
             enlarged_lattice='entire gravitational compact scalar A3 jets at counts 5 and 7, contains projection of every admissible correction in this grade',
             real_gate_decided=False,no_eigenvalue_sweep=True)
    try:
        a0,a1,e=ops(meter)
        doc.update(transposed_equation_evaluation_terms=e,
                   correction_evaluator_terms=[len(a0),len(a1)],
                   correction_evaluator_sha=C.M.hash_obj([C.M.packed(a0),C.M.packed(a1)]))
        for n,rows in [(5,a0),(7,a1)]:
            for r in sorted(range(4),key=lambda i:dim(n,i)):
                terms={k:v for k,v in rows.items() if k[0]==r}
                if not terms:
                    continue
                meter.stage=(n,r)
                bank,info=compact_values(n,r,meter)
                vv=[sum(v*col.get(k,0) for k,v in terms.items()) for col in bank]
                doc.setdefault('tested_profiles',[]).append(info|{'reads':list(map(str,vv))})
                if any(vv):
                    j=next(j for j,v in enumerate(vv) if v)
                    c=F(p['constant_coefficient'])/vv[j]
                    doc.update(row_not_separator_on_enlargement=True,
                               exact_one_read_correction={'count':n,'bidegree':r,'column':j,
                               'unscaled_read':str(vv[j]),'coefficient':str(c),
                               'target':str(F(p['constant_coefficient'])),
                               'source_evaluated_coefficients':C.M.packed(bank[j])},
                               smaller_block_missing='integral eligible-plus F lattice jet and its projected genuine gauge/relative image')
                    raise StopIteration
        doc['row_annihilates_enlarged_correction_bank']=True
    except StopIteration:
        pass
    except Bound as e:
        doc['resource_or_lift_blocker']=e.args[0]
    doc.update(work=meter.work,work_cap=CAP,elapsed_seconds=monotonic()-t0,
               peak_rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    a.out.write_text(json.dumps(doc,sort_keys=True,indent=2)+'\n')

if __name__=='__main__':
    main()
