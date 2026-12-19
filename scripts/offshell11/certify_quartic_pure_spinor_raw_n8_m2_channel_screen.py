#!/usr/bin/env python3
"""Target non-scalar DD channels, then test the exact paired hyperplane."""
from collections import defaultdict
from fractions import Fraction as F
import json
import sys

import certify_quartic_pure_spinor_raw_n8_m2_join as j

p,cl,pc=j.p,j.cl,j.pc
S=j.S
T=((0,1),(0,1),(0,1),(1,1),(1,1),(1,1))
# Each derivative-pair vertex is a genuine antisymmetric non-scalar
# 3-form or 4-form. None has an isolated scalar DD factor.
CHANNELS=(
    ('T-three-DD3-triangle',T,(1,1,1,3,3,3),(1,3),
     ((0,4,1),(2,5,1),(3,4,1),(3,5,1),(4,5,1))),
    ('T-three-DD3-triangle-double',T,(2,1,0,3,3,3),(1,3),
     ((0,4,1),(0,5,1),(3,4,1),(3,5,1),(4,5,1))),
    ('T-two-DD3-metric-edge',T,(0,1,2,3,3,3),(1,3),
     ((2,3,2),(4,5,3))),
    ('S-four-DD3-cycle',S,(2,0,3,3,3,3),(2,3),
     ((0,4,1),(0,5,1),(2,3,1),(2,5,1),(3,4,1),(4,5,1))),
    ('S-four-DD3-cycle-mixed',S,(2,2,3,3,3,3),(1,5),
     ((0,2,1),(0,3,1),(1,4,1),(2,3,1),(2,5,1),(3,4,1),(4,5,1))),
    ('T-DD3-DD4-triangle',T,(2,1,1,3,3,4),(2,5),
     ((0,3,1),(0,4,1),(1,5,1),(3,4,1),(3,5,1),(4,5,1))),
)


def clean_channels():
    for name,ty,ranks,legs,edges in CHANNELS:
        ed=defaultdict(int)
        for a,b,n in edges:ed[a,b]+=n
        assert all(ranks[i]==int(i in legs)+sum(n for (a,b),n in ed.items() if i in (a,b))
                   for i in range(6))
        yield name,(ty,ranks,legs,tuple((a,b,n) for (a,b),n in sorted(ed.items())))


class Reduced(j.Join):
    def __init__(self,data):
        self.ps=cl.Panel()
        self.tbl=cl.gram.load_gamma()
        self.panel={g:[(b,u,tuple(m)) for b,u,m in data[f'probes{g}']] for g in (3,4)}


IM='8a745a0eb8a2b88c2c40d1506a8e33c340af39cee598a356ab1ba765979993ad'
UP='f741d32c4264c63813604b9248849cdc20f0c0af1d865d679e43e6573737fe20'


def load():
    base=p.g.ROOT/'docs'
    def read(label,expected):
        path=base/f'scalar-superfield-pure-spinor-raw-n8-{label}-20261201.json'
        assert cl.rows_digest(path)==expected
        return json.loads(path.read_text())
    im=read('actual-image',IM); up=read('m2-first-join',UP)
    assert im['probes']==up['probes3'] and im['pure_point']==up['lambda_point']
    return im,up


def pack(rows):
    return [[str(x) for x in r] for r in rows]


def base_rows(im,up):
    D=[list(map(F,r[:-1])) for r in im['exact_image_and_field_rows']]
    A,B={},{}
    for g in (3,4):
        fields=up['upper_two_products_Y3' if g==3 else 'upper_two_products_d3']
        first=up['m2_two_products' if g==3 else 'm2_two_closure_columns']
        A[g]=[list(map(F,a+[c])) for (a,b),(c,d) in zip(fields,first)]
        B[g]=[list(map(F,b+[d])) for (a,b),(c,d) in zip(fields,first)]
    assert j.rank(D)==12
    assert j.rank([d+a[:-1]+b[:-1] for d,a,b in zip(D,A[3],B[3])])==24
    assert j.rank([a[:-1]+b[:-1] for a,b in zip(A[4],B[4])])==12
    assert j.rank([d+a+b for d,a,b in zip(D,A[3],B[3])])==25
    assert j.rank([a+b for a,b in zip(A[4],B[4])])==13
    assert all(4*a[-1]+13*b[-1]==0 for a,b in zip(A[3],B[3]))
    return D,A,B


def kernel(rows):
    return p.exact_kernel({i:dict(enumerate(row)) for i,row in enumerate(rows)},len(rows[0]))


def select_nonexact(D,L,C):
    _,basis=kernel(C)
    for v in basis:
        y=[sum(c*x for c,x in zip(v,row)) for row in L]
        if j.rank([d+[x] for d,x in zip(D,y)])==13:
            assert all(sum(c*x for c,x in zip(v,row))==0 for row in C)
            return dict(coefficients=v,field=[str(v) for v in y])
    return None


def rank_join(D,A,B,t):
    L={g:[[t*x+y for x,y in zip(a,b)] for a,b in zip(A[g],B[g])] for g in (3,4)}
    r,s=j.rank([d+v for d,v in zip(D,L[3])]),j.rank(L[4])
    assert r-12-s in (0,1)
    return dict(input_ratio=[str(t),1],ranks=[r,s],physical_dimension=r-12-s,
                nonexact_witness=select_nonexact(D,L[3],L[4]) if r-12-s else None)


def main():
    im,up=load();D,A,B=base_rows(im,up)
    J=Reduced(up)
    H=[d+a+b for d,a,b in zip(D,A[3],B[3])]
    checked=[];selected=None
    for name,graph in clean_channels():
        print('contracting',name,flush=True,file=sys.stderr)
        poly=j.graph_polynomial(graph,p.LAM,J.tbl)
        vals=J.field(poly)
        ar=[vals(*k) for k in J.panel[3]]
        r=j.rank([v+list(u) for v,u in zip(H,ar)])
        checked.append(dict(channel=name,symbol_sparse_terms=len(poly),rank=r,
                            field_products=pack(ar)))
        print('screen',name,'support',len(poly),'rank',r,flush=True,file=sys.stderr)
        if r==26:
            selected=(name,graph,poly,vals,ar)
            break
        assert r==25
    report=dict(schema='raw-n8-m2-reduced-nonscalar-channel-screen-v1',first_join_sha256=UP,
                actual_image_sha256=IM,paired_baseline_ranks=[25,13],
                checked=checked,relaxed_hit=None,common_input_test=None)
    if selected:
        name,graph,poly,vals,ar=selected
        words=sorted(poly)
        coefficient_checks=[(k,poly[k]) for k in (words[0],words[len(words)//2],words[-1])]
        assert all(j.reference(graph,p.LAM,w,J.tbl)==c for w,c in coefficient_checks)
        cr=[j.d_functional(vals,*k) for k in J.panel[4]]
        for g,R in ((3,ar),(4,cr)):
            for a,b,(c,d) in zip(A[g],B[g],R):
                a.append(c);b.append(d)
        L={g:[a+b for a,b in zip(A[g],B[g])] for g in (3,4)}
        FF=[d+a for d,a in zip(D,L[3])]
        assert j.rank(L[4])==13 and j.rank(FF)==26
        assert j.rank(FF+[[F(0)]*16+r for r in L[4]])==26
        witness=select_nonexact(D,L[3],L[4])
        assert witness
        report['relaxed_hit']=dict(channel=name,graph=graph,paired_ranks=[26,13],
                                   gamma_coefficient_checks=coefficient_checks,
                                   closure_products=pack(cr),nonexact_witness=witness)
        report['common_input_test']=rank_join(D,A,B,F(1))
    print(json.dumps(report,separators=(',',':')))


if __name__=='__main__':main()
