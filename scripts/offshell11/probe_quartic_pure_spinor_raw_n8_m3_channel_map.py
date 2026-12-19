#!/usr/bin/env python3
"""Irrep-adapted evaluations of existing m=3 covariants on coupled highest probes."""
from collections import Counter
from functools import lru_cache
from itertools import permutations, combinations
from math import prod
from pathlib import Path
import argparse
import hashlib
import json
import sys

import build_quartic_pure_spinor_raw_n8_m3_gamma_rank as g
import build_quartic_pure_spinor_raw_n8_m3_channel_highests as h

ROOT=Path(__file__).resolve().parents[2]
PRODUCTS=ROOT/'docs/scalar-superfield-pure-spinor-raw-n8-m3-gamma-products-20261201.json'
PRODUCTS_SHA='b9d8876d6611fcaa91a6b0ef9bc480fd9cbaae4aa7ecafc8bc25c0132c2ca92c'

@lru_cache(100000)
def factor_p(form,pos,inc,ax):
    out=[]
    sizes=tuple(s for _,_,s in inc)
    for word,z0 in form:
        if ax!=-1:
            if ax not in word:continue
            z0*=(-1)**word.index(ax)
            word=tuple(x for x in word if x!=ax)
        for parts,z in g.partition_labels(word,sizes):
            keys=[]
            for (key,j,_),part in zip(inc,parts):
                if j<pos:
                    image=tuple(g.ETA[x] for x in part)
                    z*=g.sg(image)*2**sum(bool(x) for x in part)
                    part=tuple(sorted(image))
                keys.append((key,part))
            out.append((tuple(keys),z*z0))
    return tuple(out)


@lru_cache(None)
def perms(p):
    return tuple(Counter(permutations(p)).items())


class Polar:
    def __init__(self,D,tbl):
        self.D=D
        self.tbl=tbl
        self.slots={n:[(w,sum(1<<i for i in w)) for w in combinations(D,n)] for n in range(3)}

    @lru_cache(50000)
    def form(self,typed,d,l,r):
        pair=[]
        s=1
        i=j=0
        for v in typed:
            if v:
                a=31-d[i];pair.append(a);s*=g.C[a];i+=1
            else:
                pair.append(l[j]);j+=1
        return tuple(sorted((k,s*v) for k,v in self.tbl.get((*pair,r),{}).items()))

    def assigned(self,graph,pw,lw):
        _,kind,ranks,legs,edge=graph
        tp=g.CONFIGS[kind][0]
        jobs=[]
        la=0
        components={v:pw[i] for i,v in enumerate(legs)}
        # Any vertex with no possible nonzero factor is a quick veto.
        for i,typed in enumerate(tp):
            n=2-sum(typed)
            ll=lw[la:la+n];la+=n
            inc=tuple(g.incident(i,edge))
            act=components.get(i,-1)
            terms=[]
            for ds,mask in self.slots[sum(typed)]:
                f=self.form(typed,ds,ll,ranks[i])
                if not f:continue
                v=factor_p(f,i,inc,act)
                if v:terms.append((ds,mask,v))
            if not terms:return 0
            jobs.append(terms)
        order=sorted(range(5),key=lambda i:len(jobs[i]))
        opts=[None]*5;ds=[None]*5
        def go(i,used):
            if i==5:return g.sg(sum(ds,()))*g.evaluate_product(opts)
            j=order[i];r=0
            for w,mask,z in jobs[j]:
                if mask&used:continue
                opts[j]=z;ds[j]=w
                r+=go(i+1,used|mask)
            return r
        return go(0,0)

    @lru_cache(100000)
    def numerator(self,graph,p,lw):
        # Monomial p in the Chevalley vector basis, each identified with
        # its signed vector in the literal gamma fixture.
        pw=tuple(sorted(h.VPH[j] for j in p))
        scalar=prod(h.VS[j] for j in p)
        return scalar*sum(a*b*self.assigned(graph,u,v)
                          for u,a in perms(pw) for v,b in perms(lw))

    def apply(self,graph,highest,prime):
        return sum(coef*self.numerator(graph,tuple(p),tuple(l)) for p,l,coef in highest)*pow(36,-1,prime)%prime


def products():
    assert hashlib.sha256(PRODUCTS.read_bytes()).hexdigest()==PRODUCTS_SHA
    rec=json.loads(PRODUCTS.read_text())
    selected=[]
    for q in rec['independent_columns']:
        a,b,c,d,e=q['graph']
        selected.append((a,b,tuple(c),tuple(d),tuple(e)))
    return rec,selected


def calibration(tbl,rec,graphs):
    from itertools import combinations_with_replacement
    from math import factorial
    checked=0
    # Test the polarization formula on two frozen pure dimension probes.
    for i in (0,4):
        pr=rec['probes'][i]
        d0=tuple(pr['D_exterior']);P=Polar(d0,tbl)
        coeff=dict(pr['lambda_point'])
        for graph,col in zip(graphs,rec['independent_columns']):
            result=0
            for lam in combinations_with_replacement(sorted(coeff),3):
                all_mult=prod(factorial(n) for n in Counter(lam).values())
                result+=6//all_mult*prod(coeff[j] for j in lam)*P.numerator(graph,(0,0,0),lam)
            assert result==36*col['coefficients'][i]
            checked+=1
    return checked


def run(path,limit):
    tbl=g.load_gamma()
    meta=json.loads(Path(path).read_text())
    rec,graphs=products()
    tests=calibration(tbl,rec,graphs)
    out=[];lifted=0
    for j,c in enumerate(meta['channels']):
        if limit is not None and j not in limit:continue
        exact_rows=[]
        chosen=[]
        for i,p in enumerate(meta['primes']):
            rows=[]
            for D in c['output_pivot_words_by_prime'][i]:
                probe=Polar(tuple(D),tbl)
                values=[probe.apply(graph,c['input_highest_by_prime'][i],p) for graph in graphs]
                rows.append(values)
            exact_rows.append(rows)
            basis={};cols=[]
            for k,z in enumerate(zip(*rows)):
                if g.insert(z,basis,p) is not None:cols.append(k+1)
            chosen.append(cols)
        dim=len(chosen[0])
        assert len(chosen[1])==dim,(j,chosen)
        lifted+=dim
        out.append(dict(channel_index=j,lambda_irrep=c['lambda_irrep'],exterior_irrep=c['exterior_irrep'],
                        capacity=c['capacity'],rows_by_prime=exact_rows,
                        rank_both_primes=dim,independent_graphs_by_prime=chosen))
        print(c['exterior_irrep'],'rank',dim,'/',c['capacity'],chosen,flush=True,file=sys.stderr)
    return dict(schema='raw-n8-m3-irrep-projection-evaluations-v1',
                highest_receipt_sha256=hashlib.sha256(Path(path).read_bytes()).hexdigest(),
                input_graph_product_sha256=PRODUCTS_SHA,primes=meta['primes'],
                calibrated_dirac_pure_point_evaluations=tests,channels=out,
                sum_of_channel_lower_bounds=lifted,
                scope='Block coordinate minors on coupled harmonic-input and exterior highest spaces; no common-input physical verdict.')


if __name__=='__main__':
    pa=argparse.ArgumentParser()
    pa.add_argument('highest_receipt')
    pa.add_argument('--channels',nargs='*',type=int)
    a=pa.parse_args()
    print(json.dumps(run(a.highest_receipt,a.channels),separators=(',',':')))
