#!/usr/bin/env python3
"""Finite exact closure probes on the exhibited m=3+4 raw extraction family."""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, combinations_with_replacement
from pathlib import Path
import argparse
import json
import random

import build_quartic_pure_spinor_raw_n8_m3_gamma_rank as gram
import build_quartic_pure_spinor_raw_n8_m3_pivot_rows as pc
import build_quartic_pure_spinor_raw_n8_m4 as m4
from seal_quartic_pure_spinor_raw_n8_m3_gamma_products import (
    pick, rows_digest,
)
from p06_selector_n1_128_right128_total768_highest import exact_kernel

ROOT=Path(__file__).resolve().parents[2]
PRODUCTS=ROOT/'docs/scalar-superfield-pure-spinor-raw-n8-m3-gamma-products-20261201.json'
PRODUCTS_SHA='b9d8876d6611fcaa91a6b0ef9bc480fd9cbaae4aa7ecafc8bc25c0132c2ca92c'
TARGETS={0:(('128',(3,1,1,1)),),1:(('44',(4,0,0,0)),('84',(2,2,2,0))),2:(('128',(3,1,1,1)),)}


def odd_high(dual,weights):
    cols=[u for u in range(256) if u.bit_count()%2 and weights[u]==(3,1,1,1)]
    rows=defaultdict(dict)
    for j,u in enumerate(cols):
        for r in range(4):
            for v,c in dual[r][u].items():rows[r,v][j]=c
    rank,vs=exact_kernel(rows,len(cols))
    assert rank+1==len(cols) and len(vs)==1
    out=pc.clean(dict(zip(cols,vs[0])))
    assert out=={127:1}
    return out


def sum_weight(word):
    return tuple(sum(gram.W[i][j] for i in word) for j in range(1,5))


@lru_cache(None)
def radical_masks(n):
    result=defaultdict(list)
    for mask in combinations(range(16),n):
        result[sum_weight(mask)].append(mask)
    return dict(result)


def make_candidates(tbl,max_per_b=16):
    """Exact pure point checks; bounded menu, not a search over symbols."""
    rng=random.Random(20261201)
    a_supp=[(i,) for i in range(16,32)]+list(combinations(range(16,32),2))
    r_supp=[(i,) for i in range(16)]+list(combinations(range(16),2))
    candidates={}
    for b in range(3):
        opts=[]
        if b==0:
            pools=[(a,()) for a in a_supp]
        else:
            keys=set()
            for _ in range(3400):
                keys.add((rng.choice(a_supp),rng.choice(r_supp)))
            pools=sorted(keys)
        for ac,ra in pools:
            vals=tuple((i,1) for i in ra+ac)
            if not gram.pure(vals,tbl):continue
            weights={sum_weight(e+f)
                     for e in combinations_with_replacement(ac,4-b)
                     for f in combinations_with_replacement(ra,b)}
            if not weights:continue
            for ty,wt in TARGETS[b]:
                for w in sorted(weights):
                    ww=tuple(i+j for i,j in zip(w,wt))
                    for mask in radical_masks(13+b).get(ww,()):
                        opts.append((vals,ty,mask))
        # Alternate mixed groups and number of summed labels rather than
        # exhausting any fixed low-rank pure-spinor stratum.
        opts=list(dict.fromkeys(opts))
        rng.shuffle(opts)
        opts.sort(key=lambda x:-len(x[0]))
        candidates[b]=opts[:max_per_b]
    return candidates


class Panel:
    def __init__(self):
        assert rows_digest(pc.M4)==pc.M4_SHA
        self.m4file=json.loads(pc.M4.read_text())
        d,weights,*_=pc.active_data()
        self.rows=pc.highest_duals(d,weights)
        self.rows['128']=odd_high(d,weights)
        self.source,_=pc.source_maps(d,{k:self.rows[k] for k in ('44','84')},self.m4file)
        paired=[]
        for name,w,dim in (('672',(3,3,3,3),672),('128',(3,1,1,1),128)):
            x=m4.highest(3,'symmetric',w)[0]; y=m4.highest(5,'exterior',w)[0]
            basis,_=m4.lower_basis(x,y,dim)
            paired.append(basis)
        self.paired=m4.exact_dual_evaluation(paired)

    @lru_cache(5000)
    def octads(self,ty,word):
        # word uses ordered factors, acting right-to-left. A Weyl pair is
        # handled by linear combination of ordered word and its reverse.
        row=self.rows[ty]
        f={}
        for u in range(256):
            if u.bit_count()%2:continue
            v={u:1}
            for a in reversed(word):v=pc.action(v,lambda x:pc.g(a,x))
            s=sum(row.get(x,0)*c for x,c in v.items())
            if s:f[u]=s
        return tuple(self.source_eval(f))

    def source_eval(self,row):
        return pc.evaluate_source(row,self.source)

    def accumulate(self,store,ty,w,rad0,r,mask,z,weyl):
        if rad0 is not None and rad0 not in mask:return
        word=w[0]+w[1]
        if weyl:
            assert len(w[1])==2
            a=self.octads(ty,word)
            ab=self.octads(ty,w[0]+tuple(reversed(w[1])))
            xs=[]
            for i,j in zip(a,ab):
                x=i.copy();pc.subtract(x,j,1)
                xs.append({m:F(c,2) for m,c in x.items()})
        else:xs=self.octads(ty,word)
        for dst,src in zip(store,xs):
            temp={}
            pc.add_eval(temp,rad0,src,mask,r)
            for word,value in temp.items():
                out=word+tuple(16+i for i in w[1])
                dst[out]+=z*value

    def m3_rows(self,b,lam,ty,mask):
        a=[(i-16,c) for i,c in lam if i>=16]
        r=[(i,c) for i,c in lam if i<16]
        Ar=[defaultdict(F),defaultdict(F)]
        Rr=[defaultdict(F),defaultdict(F)]
        if b<=2:
            active=2-b
            for at in combinations(range(16),active):
                for i,c in a:
                    self.accumulate(Ar,ty,((i,),at),None,5+b,mask,c,active==2)
        if b:
            active=3-b
            for at in combinations(range(16),active):
                for i,c in r:
                    self.accumulate(Rr,ty,((),at),i,4+b,mask,c*((-1)**active),active==2)
        a=tuple(pc.clean(d) for d in Ar);r=tuple(pc.clean(d) for d in Rr)
        return a,r

    def m4_row(self,b,lam,ty,mask):
        if b>1:return [F(0)]*3
        a=tuple(i-16 for i,c in lam if i>=16 and c==1)
        assert len(a)==sum(i>=16 for i,c in lam)
        x=m4.cube_evaluation(a,self.paired)
        order=((0,1),(1,0),(1,1))
        out=[]
        for j,s in order:
            v=F(0)
            if b==0:
                for i,c in lam:
                    if i<16:continue
                    zs=m4.wedge(x[j],self.octads(ty,(i-16,))[s])
                    v+=c*zs.get(mask,0)
            else:
                z=m4.wedge(x[j],self.octads(ty,())[s])
                for i,c in lam:
                    if i>=16:continue
                    v+=c*m4.wedge({(i,):1},z).get(mask,0)
            out.append(v)
        return out


def qcoef(memo,d,probe,g):
    if d not in memo:
        probe.D=d;memo[d]=probe.coefficient(g)
    return memo[d]


def actual_row(tbl,ps,gs,b,lam,ty,mask,delta):
    assert gram.pure(lam,tbl)
    a,r=ps.m3_rows(b,lam,ty,mask)
    p4=ps.m4_row(b,lam,ty,mask)
    scanner=gram.Probe(lam,(),tbl)
    ra=[];rr=[]
    for g in gs:
        memo={}
        for ai,ri in zip(a,r):
            ra.append(sum(v*qcoef(memo,d,scanner,g) for d,v in ai.items()))
            rr.append(sum(v*qcoef(memo,d,scanner,g) for d,v in ri.items()))
    corrected=[x+y+sum(z*c for z,c in zip(p4,ds)) for x,y,ds in zip(ra,rr,delta)]
    return dict(b=b,lambda_point=lam,physical_dual=ty,wedge=mask,
                dA=[str(x) for x in ra],dR=[str(x) for x in rr],
                m4=[str(x) for x in p4],corrected=[str(x) for x in corrected],
                covector_support=[list(map(len,a)),list(map(len,r))])


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--max-rows-per-b',type=int,default=6)
    ap.add_argument('--selection')
    ap.add_argument('--progress')
    args=ap.parse_args()
    assert rows_digest(PRODUCTS)==PRODUCTS_SHA
    rec=json.loads(PRODUCTS.read_text())
    tbl=gram.load_gamma()
    probes,gs=pick(tbl,str(PRODUCTS))
    delta=[[F(c) for c in a['products'][src]['delta_m4']]
           for a in rec['actual_product_closure_rows'] for src in ('44','84')]
    ps=Panel()
    basis={};raw=[]
    j0=rec['b2_closure_witness']
    fixed=(tuple(tuple(x) for x in j0['lambda_point']),'128',tuple(j0['output_wedge']))
    if args.selection:
        items=[(r['b'],tuple(tuple(x) for x in r['lambda_point']),
                r['physical_dual'],tuple(r['wedge'])) for r in json.loads(Path(args.selection).read_text())['probes']]
    else:
        cases=make_candidates(tbl,args.max_rows_per_b)
        cases[2]=[fixed]+[x for x in cases[2] if x!=fixed]
        items=[(b,*cases[b][i]) for i in range(max(map(len,cases.values())))
               for b in (2,0,1) if i<len(cases[b])]
    for b,lam,ty,mask in items:
        row=actual_row(tbl,ps,gs,b,lam,ty,mask,delta)
        if (lam,ty,mask)==fixed and b==2:
            assert row['corrected']==j0['residual'] and row['dR']==j0['dR'] and row['dA']==j0['dA']
        v=[F(x) for x in row['corrected']]
        q=[x.numerator*pow(x.denominator,-1,gram.PRIME)%gram.PRIME for x in v]
        hit=gram.insert(q,basis,gram.PRIME)
        row['new_pivot']=hit
        raw.append(row)
        print('probe',len(raw),'b',b,'rank',len(basis),'active/radical supports',row['covector_support'],flush=True,file=__import__('sys').stderr)
        if args.progress:
            Path(args.progress).write_text(json.dumps(dict(probes=raw,rank=len(basis))))
        if len(basis)==10:break
    print(json.dumps(dict(schema='raw-n8-m3-m4-joined-closure-probes-v1',
                          prior_receipt=PRODUCTS_SHA,prime=gram.PRIME,probes=raw,
                          exact_rank_lower_bound=len(basis),conditional_rank_upper_bound=10,
                          scope='Rank ten certifies complete closure on the corrected family under the reference cohomology. Lower rank does not certify a kernel of the full differential.'),separators=(',',':')))


if __name__=='__main__':
    main()
