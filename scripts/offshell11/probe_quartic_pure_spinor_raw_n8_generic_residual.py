#!/usr/bin/env python3
"""Bounded exact residual attempts for the single generic line at [1:1]."""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from pathlib import Path
import json
import random
import sys

import evaluate_quartic_pure_spinor_raw_n8_m3_projected_products as proj
import probe_quartic_pure_spinor_raw_n8_joined_closure as cl
from build_quartic_pure_spinor_raw_n8_m3_channel_highests import sr

ROOT=Path(__file__).resolve().parents[2]
PENCIL=ROOT/'docs/scalar-superfield-pure-spinor-raw-n8-expanded-pencil-20261201.json'
PENCIL_SHA='12138e7ab2f7f4485953e1c0c38240c8fb341d91794474b44b0503d3caeee390'
QPRIME=65521


def lower(i,r):
    return next((j for j in range(32) if sr(j,r)==i),-1)


def jac(lam,tbl):
    basis={}
    for k in range(11):
        vals=[sum(a*tbl.get((i,j,1),{}).get((k,),0) for i,a in lam) for j in range(32)]
        cl.gram.insert(vals,basis,QPRIME)
    return len(basis)


def seeds(tbl,limit):
    rng=random.Random(781955)
    # Start from independent elementary pairs, then apply actual Chevalley
    # unipotents to the spinor. All emitted points separately pass Q=0.
    basic=[((i,1),(j,1)) for i in range(32) for j in range(i+1,32)
           if cl.gram.pure(((i,1),(j,1)),tbl)]
    high=[x for x in basic if jac(x,tbl)==9]
    if not high:
        best=max(jac(x,tbl) for x in basic)
        high=[x for x in basic if jac(x,tbl)==best]
    points={}
    for _ in range(300):
        v=dict(rng.choice(high))
        for j in range(6+rng.randrange(4)):
            r=rng.randrange(5);f=rng.choice((sr,lower));t=rng.choice((-2,-1,1,2))
            y=dict(v)
            for i,c in v.items():
                q=f(i,r)
                if q>=0:y[q]=y.get(q,0)+t*c
            v=cl.pc.clean(y)
        lam=tuple(sorted(v.items()))
        if not (any(i<16 for i in v) and any(i>=16 for i in v)):continue
        if not 4<=len(v)<=10:continue
        if lam in points:continue
        assert cl.gram.pure(lam,tbl)
        points[lam]=jac(lam,tbl)
        if len(points)>=limit:break
    return points


def cube_p(lam,cache):
    value=defaultdict(lambda:defaultdict(int))
    for word in product(lam,repeat=3):
        w=tuple(sorted(i for i,_ in word)); c=1
        for _,v in word:c*=v
        value[cl.m4.weight(w)][w]+=c
    outputs=[defaultdict(F),defaultdict(F)]
    for w,a in value.items():
        r=cache[w]
        cl.m4.clean(a)
        a=dict(cl.m4.clean(a))
        while a:
            j=min(a);v=a[j]
            aa,bb=r[j]
            cl.m4.subtract(a,aa,v)
            for dst,src in zip(outputs,bb):
                cl.m4.subtract(dst,src,-v)
    return tuple(cl.m4.clean(q) for q in outputs)


def m4_row(ps,b,lam,ty,mask):
    if b>1:return [F(0)]*3
    aa=tuple((j-16,c) for j,c in lam if j>=16)
    x=cube_p(aa,ps.paired)
    out=[]
    for j,s in ((0,1),(1,0),(1,1)):
        z=F(0)
        if b==0:
            for i,c in aa:z+=c*cl.m4.wedge(x[j],ps.octads(ty,(i,))[s]).get(mask,0)
        else:
            base=cl.m4.wedge(x[j],ps.octads(ty,())[s])
            for i,c in lam:
                if i<16:z+=c*cl.m4.wedge({(i,):1},base).get(mask,0)
        out.append(z)
    return out


class Generic:
    def __init__(self):
        meta=json.loads(proj.HIGH.read_text());prior=json.loads(proj.EVAL.read_text())
        graph_receipt,self.g=proj.pm.products()
        self.tbl=cl.gram.load_gamma()
        self.channels=[proj.Channel(meta['channels'][i]['exterior_irrep'],j,self.tbl,self.g,meta['channels'][i],prior['channels'][i])
                       for i,j in ((0,[1]),(2,[1,4]))]
        self.ps=cl.Panel()

    def row(self,b,lam,ty,mask):
        assert cl.gram.pure(lam,self.tbl)
        av,rv=self.ps.m3_rows(b,lam,ty,mask)
        # The chosen input is u44+u84.
        def merge(d):
            y=dict(d[0]);cl.pc.sparse_add(y,d[1]);return y
        a,r=merge(av),merge(rv)
        pro=cl.gram.Probe(lam,(),self.tbl)
        raw=[]
        for gi,mul in ((1,1680),(2,51)):
            mem={}
            terms=[sum(c*cl.qcoef(mem,w,pro,self.g[gi]) for w,c in d.items()) for d in (a,r)]
            raw.append((gi+1,mul,terms))
        for k,coef,v in ((9,676,self.channels[0].on_point(lam)[0]),
                        (10,1260,self.channels[1].on_point(lam)[0])):
            raw.append((k,coef,[sum(c*v.get(w,0) for w,c in d.items()) for d in (a,r)]))
        q=[sum(x[1]*x[2][j] for x in raw) for j in range(2)]
        # At t=1 input [1:1] gives W coefficients (c1,c2,c3) below.
        W=m4_row(self.ps,b,lam,ty,mask)
        w=sum(x*y for x,y in zip(W,(-103219200,-107520,-107520)))
        out=sum(q)+w
        return dict(b=b,lambda_point=lam,active_dual=ty,output_mask=mask,
                    jacobian_rank_mod_65521=jac(lam,self.tbl),
                    source_terms=[dict(symbol=i,coefficient=m,dA=str(v[0]),dR=str(v[1])) for i,m,v in raw],
                    dA=str(q[0]),dR=str(q[1]),m4_terms=[str(v) for v in W],m4=str(w),residual=str(out))


def candidates(x,max_rows):
    points=seeds(x.tbl,16)
    proposed={}
    for band in (2,1,0):
        opts=[]
        for lam,n in points.items():
            a=[i for i,c in lam if i>=16]
            r=[i for i,c in lam if i<16]
            weights={cl.sum_weight(u+v)
                     for u in combinations_with_replacement(a,4-band)
                     for v in combinations_with_replacement(r,band)}
            for ty,wt in cl.TARGETS[band]:
                for w in sorted(weights):
                    for mask in cl.radical_masks(13+band).get(tuple(i+j for i,j in zip(w,wt)),()):
                        opts.append((band,lam,ty,mask))
        rng=random.Random(71+band);rng.shuffle(opts)
        proposed[band]=opts[:max_rows]
    return [proposed[b][i] for i in range(max_rows) for b in (2,1,0) if i<len(proposed[b])]


def main():
    pa=argparse.ArgumentParser();pa.add_argument('--rows-per-band',type=int,default=5)
    pa.add_argument('--fixed-witness')
    a=pa.parse_args()
    assert cl.rows_digest(PENCIL)==PENCIL_SHA
    x=Generic()
    if a.fixed_witness:
        r=json.loads(Path(a.fixed_witness).read_text())['rows'][-1]
        go=[(r['b'],tuple(tuple(v) for v in r['lambda_point']),
             r['active_dual'],tuple(r['output_mask']))]
    else:go=candidates(x,a.rows_per_band)
    out=[]
    for row in go:
        c=x.row(*row)
        out.append(c)
        print('row',len(out),'band',c['b'],'residual',c['residual'],flush=True,file=sys.stderr)
        if F(c['residual']):break
    print(json.dumps(dict(schema='raw-n8-generic-line-bounded-exact-residual-v1',
                         pencil_sha256=PENCIL_SHA,rows=out,
                         separating_residual_found=bool(out and F(out[-1]['residual'])),
                         boundary='Nonzero exact residual refutes closure; zero samples are not a closure certificate.'),
                    separators=(',',':')))

if __name__=='__main__':
    main()
