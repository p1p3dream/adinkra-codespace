#!/usr/bin/env python3
"""Exact product probes by transferring an exterior projector to coupled input."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement
from math import factorial, prod
from pathlib import Path
import json
import sys

import sympy as sp

import build_quartic_pure_spinor_raw_n8_m3_channel_highests as h
import probe_quartic_pure_spinor_raw_n8_m3_channel_map as pm
import probe_quartic_pure_spinor_raw_n8_joined_closure as cl
from p06_selector_n1_128_right128_total768_highest import exact_kernel

ROOT=Path(__file__).resolve().parents[2]
D=ROOT/'docs'
PREFIX='scalar-superfield-pure-spinor-raw-n8-'
HIGH=D/(PREFIX+'m3-channel-highests-20261201.json')
EVAL=D/(PREFIX+'m3-channel-evaluations-20261201.json')
COMP=D/(PREFIX+'m3-complement-20261201.json')
CLOSE=D/(PREFIX+'m3-m4-closure-probes-20261201.json')
PIV=D/(PREFIX+'m3-pivot-rows-20261201.json')
PRIME=h.P
SL=[{h.sr(i,r):i for i in range(32) if h.sr(i,r)>=0} for r in range(5)]
ROOTS=[tuple(2 if j==i else -2 if j==i+1 else 0 for j in range(5)) for i in range(5)]


def update(out,src,mult=1):
    for w,c in src.items():
        v=out.get(w,0)+mult*c
        if v:out[w]=v
        else:out.pop(w,None)


def lowers(i,r,is_p):
    if is_p:
        return h.vec.vector_action(i,r,False)
    q=SL[r].get(i)
    return None if q is None else (q,1)


def one_step(i,r,positive,is_p):
    if not positive:return lowers(i,r,is_p)
    if is_p:return h.vec.vector_action(i,r,True)
    q=h.sr(i,r)
    return None if q<0 else (q,1)


@lru_cache(None)
def spower(i,r,inv,is_p):
    state={i:F(1)}
    for positive,mul in ((True,-1 if inv else 1),(False,1 if inv else -1),
                         (True,-1 if inv else 1)):
        acc=dict(state);piece=state
        for k in range(1,4):
            next_={}
            for j,v in piece.items():
                q=one_step(j,r,positive,is_p)
                if q is not None:update(next_,{q[0]:v*q[1]})
            piece=next_
            if not piece:break
            update(acc,piece,F(mul**k,factorial(k)))
        state=acc
    assert len(state)==1
    j,v=next(iter(state.items()))
    assert abs(v)==1
    return j,int(v)


def reflections(w):
    word=[]
    w=list(w)
    while True:
        j=next((i for i in range(4) if w[i]<w[i+1]),None)
        if j is not None:
            w[j],w[j+1]=w[j+1],w[j]
        elif w[4]<0:j=4;w[4]*=-1
        else:break
        word.append(j)
    return tuple(w),word


def change(word,refs,is_p=False,exterior=False,inverse=False):
    s=1
    for r in refs:
        image=[spower(i,r,inverse,is_p) for i in word]
        word=tuple(i for i,c in image)
        s*=prod(c for i,c in image)
        if exterior:s*=h.gamma.sg(word)
        word=tuple(sorted(word))
    return word,s


@lru_cache(500000)
def sym_step(word,r,is_p):
    out={}
    for k,i in enumerate(word):
        q=lowers(i,r,is_p)
        if q:update(out,{tuple(sorted(word[:k]+(q[0],)+word[k+1:])):q[1]})
    return tuple(out.items())


def lower_input(v,r):
    out={}
    for (p,l),c in v.items():
        for a,k in sym_step(p,r,True):update(out,{(a,l):c*k})
        for a,k in sym_step(l,r,False):update(out,{(p,a):c*k})
    return out


@lru_cache(500000)
def ext_step(word,r):
    out={}
    for k,i in enumerate(word):
        q=lowers(i,r,False)
        if q and q[0] not in word:
            a=word[:k]+(q[0],)+word[k+1:]
            update(out,{tuple(sorted(a)):h.gamma.sg(a)*q[1]})
    return tuple(out.items())


def lower_ext(v,r):
    out={}
    for word,c in v.items():
        for a,s in ext_step(word,r):update(out,{a:c*s})
    return out


def independent_mod(v,piv):
    q={i:c%PRIME for i,c in v.items() if c%PRIME}
    while q:
        i=min(q);a=q[i]
        if i not in piv:
            inv=pow(a,-1,PRIME)
            piv[i]={j:c*inv%PRIME for j,c in q.items()}
            return True
        for j,c in piv[i].items():
            z=(q.get(j,0)-a*c)%PRIME
            if z:q[j]=z
            else:q.pop(j,None)
    return False


@lru_cache(None)
def norm(key):
    p,l=key
    # Compact contravariant form: the zero-weight vector state has norm 2,
    # all other vector and all spinor weight states have norm 1.
    # The common symmetric tensor factors 1/3! may be omitted on each factor.
    return (2**p.count(10))*prod(factorial(i) for i in Counter(p).values())*prod(factorial(i) for i in Counter(l).values())


def dot(a,b):
    if len(b)<len(a):a,b=b,a
    return sum(x*b.get(k,0)*norm(k) for k,x in a.items())


def exact_high(n,rows,expected):
    rank,vs=exact_kernel(dict(enumerate(sorted(rows.values(),key=len))),n)
    assert rank+expected==n
    out=[{i:c for i,c in enumerate(v) if c} for v in vs]
    assert all(all(sum(c*v.get(i,0) for i,c in row.items())==0 for row in rows.values()) for v in out)
    return out


def check_form():
    for is_p,n in ((False,32),(True,11)):
        for r in range(5):
            for i in range(n):
                q=one_step(i,r,True,is_p)
                if q is not None:
                    j,c=q
                    back=one_step(j,r,False,is_p)
                    assert back and back[0]==i
                    assert c*(2 if is_p and j==10 else 1)==back[1]*(2 if is_p and i==10 else 1)
                j,c=spower(i,r,False,is_p)
                k,z=spower(j,r,True,is_p)
                assert k==i and c*z==1


class Channel:
    def __init__(self,mu,nums,tbl,graphs,prev,base):
        self.mu=tuple(mu);self.nums=nums;self.max_gram=0
        self.ch=h.reps.weyl_character(self.mu)
        mul=prev['capacity']
        ins,rows,mod=h.build_input(self.mu,tbl)
        hin=exact_high(len(ins),rows,1)[0]
        self.seed={ins[i]:v for i,v in hin.items()}
        outs,rows2,mo=h.build_output(self.mu,mul)
        hv=exact_high(len(outs),rows2,mul)
        self.ext=[{outs[i]:c for i,c in v.items()} for v in hv]
        support=sorted(set().union(*(set(v) for v in self.ext)))
        picks=[]
        for w in support:
            candidate=picks+[w]
            if sp.Matrix([[v.get(k,0) for v in self.ext] for k in candidate]).rank()>len(picks):
                picks=candidate
                if len(picks)==mul:break
        assert len(picks)==mul
        A=sp.Matrix([[v.get(w,0) for v in self.ext] for w in picks])
        values=[]
        for d in picks:
            probe=pm.Polar(d,tbl)
            values.append([F(sum(c*probe.numerator(graphs[j-1],p,l) for (p,l),c in self.seed.items()),36) for j in nums])
        self.coef=A.inv()*sp.Matrix(values)
        # Independent replay of both archived modular channel probes, using
        # the exact highest input normalized here by its primitive integer line.
        mods=[]
        for ip,prime in enumerate((h.P,h.P2)):
            _,vv=mod[ip];m=vv[0]
            key=next(i for i,c in m.items() if c==1 and hin.get(i,0)%prime)
            f=hin[key]%prime
            assert all(hin.get(i,0)%prime==f*m.get(i,0)%prime for i in range(len(ins)))
            given=base['rows_by_prime'][ip]
            checked=0
            for dd,row in zip(prev['output_pivot_words_by_prime'][ip],given):
                for k,j in enumerate(nums):
                    z=F(sum(b.get(tuple(dd),0)*self.coef[i,k] for i,b in enumerate(self.ext)))
                    assert (z.numerator*pow(z.denominator,-1,prime)-f*row[j-1])%prime==0
                    checked+=1
            mods.append(checked)
        self.normal=dict(mu=self.mu,graph_labels=nums,input_nonzero=len(self.seed),
                        output_highest_supports=[len(v) for v in self.ext],
                        exact_highest_matrix=[[str(v) for v in row] for row in self.coef.tolist()],
                        prior_modular_entries_recovered=mods,
                        selected_exact_exterior_probes=picks)

    @lru_cache(None)
    def basis(self,w):
        if w==self.mu:return [(self.seed,self.ext)]
        expected=self.ch[w]
        chosen=[];piv={}
        for r,root in enumerate(ROOTS):
            parent=h.pair_add(w,root)
            if parent not in self.ch:continue
            for a,bs in self.basis(parent):
                x=lower_input(a,r)
                if independent_mod(x,piv):
                    chosen.append((x,[lower_ext(b,r) for b in bs]))
                    if len(chosen)==expected:return chosen
        raise AssertionError((self.mu,w,expected,len(chosen)))

    @lru_cache(None)
    def factor(self,w):
        rows=self.basis(w)
        self.max_gram=max(self.max_gram,len(rows))
        M=sp.Matrix([[dot(a,b) for b,_ in rows] for a,_ in rows])
        inv=M.inv()
        assert M*inv==sp.eye(len(rows))
        return rows,[[F(c) for c in row] for row in inv.tolist()]

    @lru_cache(1000)
    def on_word(self,l):
        p=(0,0,0)
        w=h.pair_add((6,0,0,0,0),h.weight(l,h.gamma.W))
        if w not in self.ch:return [{} for _ in self.nums]
        mu,refs=reflections(w)
        p,a=change(p,refs,is_p=True)
        l,b=change(l,refs)
        key=(p,l)
        rows,G=self.factor(mu)
        rhs=[a*b*norm(key)*x.get(key,0) for x,_ in rows]
        coeff=[sum(x*y for x,y in zip(row,rhs)) for row in G]
        out=[{} for _ in self.nums]
        for v,(_,olds) in zip(coeff,rows):
            if not v:continue
            for j,ext in enumerate(olds):
                for k,t in enumerate(out):
                    c=v*F(self.coef[j,k])
                    if c:update(t,ext,c)
        result=[{} for _ in self.nums]
        for d,y in zip(result,out):
            for key,val in y.items():
                z,phase=change(key,reversed(refs),exterior=True,inverse=True)
                # reversed(refs) is used afresh for each monomial.
                update(d,{z:phase*val})
        return result

    @lru_cache(100)
    def on_point(self,lam):
        ps=dict(lam)
        out=[{} for _ in self.nums]
        for row in combinations_with_replacement(sorted(ps),3):
            scale=6//prod(factorial(c) for c in Counter(row).values())*prod(ps[i] for i in row)
            for j,value in enumerate(self.on_word(row)):
                update(out[j],value,scale)
        return out


def contractions(a,r,ys):
    return [[sum(x.get(d,0)*c for d,c in v.items()) for x in ys] for v in (a,r)]


def run():
    check_form()
    meta=json.loads(HIGH.read_text()); data=json.loads(EVAL.read_text())
    proofs=json.loads(COMP.read_text())
    assert cl.rows_digest(HIGH)==proofs['highest_sha256'] and cl.rows_digest(EVAL)==proofs['irrep_evaluation_sha256']
    tbl=h.gamma.load_gamma()
    previous,graphs=pm.products()
    probes=json.loads(CLOSE.read_text()); pivdata=json.loads(PIV.read_text())
    targets=[]
    for i,ns in ((0,[1]),(2,[1,4])):
        r=meta['channels'][i]
        targets.append(Channel(r['exterior_irrep'],ns,tbl,graphs,r,data['channels'][i]))
        print('normalized',targets[-1].normal,flush=True,file=sys.stderr)
    ps=cl.Panel()
    def values(lam):
        assert h.gamma.pure(lam,tbl)
        return sum((x.on_point(lam) for x in targets),[])
    product_piv=[]
    for p in pivdata['panels']:
        pr=p['reference_m4_probe']
        lam=tuple(sorted([(16+i,1) for i in pr['active_sum_labels']]+[(pr['radical_label'],1)]))
        product_piv.append(closure_one(ps,values,1,lam,pr['physical_type'],tuple(pr['output_wedge'])))
    # product order 135.X1 on 44/84; 215.X1 on 44/84; 215.X4 on 44/84.
    I=[[F(v) for v in p] for p in pivdata['pivot_inverse']]
    q=[[F(row['sum'][j]) for row in product_piv] for j in range(6)]
    corrections=[[-sum(a*b for a,b in zip(r,row)) for r in I] for row in q]
    P=[[F(p['reference_m4_probe']['row'][j]) for j in (1,2,3)] for p in pivdata['panels']]
    assert all(q[j][i]+sum(a*b for a,b in zip(P[i],c))==0 for j,c in enumerate(corrections) for i in range(3))
    output=[]
    for k,pr in enumerate(probes['probes']):
        b=pr['b'];ty=pr['physical_dual'];lam=tuple(tuple(x) for x in pr['lambda_point']);mask=tuple(pr['wedge'])
        row=closure_one(ps,values,b,lam,ty,mask)
        m4=list(map(F,pr['m4']))
        out=[F(v)+sum(a*b for a,b in zip(m4,delta)) for v,delta in zip(row['sum'],corrections)]
        row['corrected']=[str(i) for i in out]
        output.append(row)
        print('closure row',k+1,flush=True,file=sys.stderr)
    # Direct nonzero output certificate for the primitive generic pencil
    # line evaluated at [a:b]=[1:1]. The m4 products have b=0, so this b=1
    # component is unaffected by their coefficients.
    lam=((9,1),(14,1),(31,1))
    mask=(0,1,2,3,4,5,7,9,10,11,12,13,14,15)
    covectors=[defaultdict(F),defaultdict(F)]
    for u in range(16):
        ps.accumulate(covectors,'128',((),(u,)),None,6,mask,1,False)
    cols=values(lam)
    z=[sum(c*v.get(w,0) for t in covectors for w,c in t.items()) for v in cols[:2]]
    ch=h.gamma.Probe(lam,(),tbl)
    for graph in graphs[1:3]:
        mem={}
        z.append(sum(c*cl.qcoef(mem,w,ch,graph) for t in covectors for w,c in t.items()))
    assert z==[0,-110592,55296,0]
    fld=sum(c*v for c,v in zip((676,1260,1680,51),z))
    assert fld==-46448640
    field_witness=dict(a_b=[1,1],b=1,lambda_point=lam,wedge=mask,physical_dual='128',
                       coordinates=str(fld),column_order=[9,10,2,3],unscaled_columns=[str(v) for v in z])
    return dict(schema='raw-n8-m3-projected-symbol-actual-products-v1',
                complement_sha256=cl.rows_digest(COMP),closure_sha256=cl.rows_digest(CLOSE),
                normalization=[x.normal for x in targets],shared_b1_rows=product_piv,
                projection_basis_sizes=dict(weight_bases_combined=targets[0].basis.cache_info().currsize,
                                            gram_blocks_combined=targets[0].factor.cache_info().currsize,
                                            max_exact_gram=max(x.max_gram for x in targets)),
                generic_nonzero_output=field_witness,
                delta_m4=[[str(x) for x in c] for c in corrections],
                closure_rows=output)


def closure_one(ps,values,b,lam,ty,mask):
    a,r=ps.m3_rows(b,lam,ty,mask)
    vs=values(lam)
    R=[];A=[]
    for z in vs:
        for x,y in zip(a,r):
            A.append(sum(c*z.get(w,0) for w,c in x.items()))
            R.append(sum(c*z.get(w,0) for w,c in y.items()))
    return dict(dA=[str(v) for v in A],dR=[str(v) for v in R],
                sum=[str(x+y) for x,y in zip(A,R)])


if __name__=='__main__':
    print(json.dumps(run(),separators=(',',':')))
