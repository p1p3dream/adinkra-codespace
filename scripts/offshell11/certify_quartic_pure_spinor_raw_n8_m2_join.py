#!/usr/bin/env python3
"""Bounded m=2 global gamma symbol and exact fixed common-input join."""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations
import json
import sys

import certify_quartic_pure_spinor_raw_n8_orbit_separation as p

cl=p.cl
gram=cl.gram
pc=cl.pc
EDGES=tuple(combinations(range(6),2))
S=((0,0),(0,1),(1,1),(1,1),(1,1),(1,1))
# One bounded covariant. The only shared vector index block is the
# rank-two edge joining the lambda-lambda and derivative-pair factors.
GRAPH=(S,(2,1,3,0,0,0),(1,2),((0,2,2),))


def sign_masks(x,y):
    s=0
    while y:
        q=y&-y
        s^=(x//q).bit_count()&1
        y-=q
    return -1 if s else 1


def pmadd(dst,x,y,c):
    for i,a in x.items():
        for j,b in y.items():
            if not i&j:
                z=i|j
                dst[z]+=c*a*b*sign_masks(i,j)


def wedge(x,y):
    z=defaultdict(int)
    pmadd(z,x,y,1)
    return gram.clean(z)


def canonical_word(x):
    return tuple(i for i in range(32) if x>>i&1)


def incidence(v,edges):
    return tuple((EDGES.index((i,j)), j if i==v else i,n)
                 for i,j,n in edges if v in (i,j))


def graph_polynomial(graph,lam,tbl):
    types,ranks,legs,edges=graph
    assert sum(map(sum,types))==9 and len(legs)==2
    for i in range(6):
        assert ranks[i]==int(i in legs)+sum(n for a,b,n in edges if i in (a,b))
    jobs=[]
    probe=gram.Probe(lam,(),tbl)
    for v,typed in enumerate(types):
        store=defaultdict(lambda:defaultdict(int))
        for D in combinations(range(32),sum(typed)):
            m=sum(1<<i for i in D)
            form=probe.form(typed,D,ranks[v])
            for k,c in gram.factor(form,v,incidence(v,edges),v in legs):
                store[k][m]+=c
        jobs.append({k:gram.clean(q) for k,q in store.items() if any(q.values())})
    # Group connected components to avoid expanding disconnected DD powers
    # before applying their few scalar-pair factors.
    components=[]
    unseen=set(range(6))
    while unseen:
        c={min(unseen)}
        while True:
            ext=c|{v for i,j,n in edges if c&{i,j} for v in (i,j)}
            if ext==c:break
            c=ext
        unseen-=c
        components.append(tuple(sorted(c)))
    value={0:1};order=[]
    for comp in components:
        z={():{0:1}}
        for v in comp:
            out=defaultdict(lambda:defaultdict(int))
            incoming={k for k,_,_ in incidence(v,edges)}
            for x,A in z.items():
                marks=dict(x)
                for y,B in jobs[v].items():
                    if any(k in marks and marks[k]!=q for k,q in y):continue
                    key=tuple(sorted([(k,q) for k,q in x if k not in incoming]+
                                     [(k,q) for k,q in y if k not in marks]))
                    pmadd(out[key],A,B,1)
            z={k:gram.clean(q) for k,q in out.items() if any(q.values())}
            if not z:break
        if not z:return {}
        assert set(z)=={()}
        value=wedge(value,z[()])
        order+=list(comp)
    sign=gram.sg([i for i in order if sum(types[i])%2])
    return {canonical_word(k):sign*c for k,c in value.items()}


def reference(graph,lam,D,tbl):
    types,ranks,legs,ed=graph
    probe=gram.Probe(lam,D,tbl)
    jobs=[]
    for v,typed in enumerate(types):
        opts={}
        for d in combinations(D,sum(typed)):
            a=gram.factor(probe.form(typed,d,ranks[v]),v,incidence(v,ed),v in legs)
            if a:opts[d]=a
        jobs.append(opts)
    def contract(i,seen):
        if i==6:return 1
        out=0
        for ads,c in active[i]:
            if all(k not in seen or seen[k]==s for k,s in ads):
                out+=c*contract(i+1,seen|dict(ads))
        return out
    ans=0
    for words,sgn in gram.partition_labels(D,tuple(map(sum,types))):
        active=[o.get(d) for d,o in zip(words,jobs)]
        if all(active):ans+=sgn*contract(0,{})
    return ans


@lru_cache(None)
def adjoint_weyl(u,word):
    if not word:return {u:F(1)}
    i,*tail=word
    w=list(tail)
    out={}
    # W(i,I)=g(i)W(I)-sum_j (-1)^j h(i,I_j)W(I\I_j).
    # Apply this identity to the row on the left.
    for v,s in pc.g(15-i,u).items():
        # The complementary generator only locates the unique possible input.
        pc.sparse_add(out,adjoint_weyl(v,tuple(w)),pc.g(i,v).get(u,0))
    for j,k in enumerate(w):
        if i+k==15:
            h=-(-1)**((i&5).bit_count())
            pc.sparse_add(out,adjoint_weyl(u,tuple(w[:j]+w[j+1:])),-(-1)**j*h)
    return pc.clean(out)


def verify_weyl():
    packets=((0,15),(0,7,15),(0,1,14,15),(1,4,11,14),(0,1,4,8))
    for w in packets:
        terms=tuple((z,pc.sign(z)) for z in permutations(w))
        for u in range(256):
            expected={}
            for order,sgn in terms:
                row={u:F(sgn,len(terms))}
                for i in order:
                    nxt={}
                    for v,c in row.items():
                        for k in pc.g(15-i,v):
                            nxt[k]=nxt.get(k,0)+c*pc.g(i,k).get(v,0)
                    row=pc.clean(nxt)
                pc.sparse_add(expected,row)
            assert expected==adjoint_weyl(u,w)
    return len(packets)*256


def d_functional(coord,b,u,m):
    out=[F(0),F(0)]
    for j,c in p.LAM:
        if j>=16:
            k=j-16
            v=u^(1<<min(k,15-k))
            coeff=c*pc.g(k,v).get(u,0)
            x=(b,v,m)
        elif j in m and b:
            q=tuple(k for k in m if k!=j)
            coeff=c*pc.sign((j,)+q)*(-1)**u.bit_count()
            x=(b-1,u,q)
        else:continue
        if coeff:
            for s,z in enumerate(coord(*x)):out[s]+=coeff*z
    return tuple(out)


class Join:
    def __init__(self):
        m=p.g.proj
        self.G=p.g.Generic()
        self.ps=self.G.ps
        self.tbl=self.G.tbl
        self.gprobe=gram.Probe(p.LAM,(),self.tbl)
        self.mem=[{} for _ in range(8)]
        meta=json.loads(m.HIGH.read_text());prior=json.loads(m.EVAL.read_text())
        ch=m.Channel(meta['channels'][2]['exterior_irrep'],[1,4],self.tbl,self.G.g,
                     meta['channels'][2],prior['channels'][2])
        self.z=self.G.channels[0].on_point(p.LAM)+ch.on_point(p.LAM)
        self.m4=p.g.cube_p(tuple((i-16,c) for i,c in p.LAM if i>=16),self.ps.paired)
        labels=p.lie_group();ker=p.stab(labels,self.tbl)
        real=p.action_matrices(labels,ker)
        _,w,*_=pc.active_data()
        self.panel={g:[(b,u,m) for b in range(4)
                       for u,m in p.separating(real,g,b,w)['complete_coordinate_probes']]
                    for g in (3,4)}

    @lru_cache(None)
    def cov(self,a,b,u,m):
        if a<0 or b>3:return {},{}
        dst=[defaultdict(F),defaultdict(F)]
        for word in combinations(range(16),a):
            act=adjoint_weyl(u,word)
            if not act:continue
            for d,q in zip(dst,self.ps.source_eval(act)):
                tmp={}
                pc.add_eval(tmp,None,q,m,5+b)
                for op,c in tmp.items():
                    d[op+tuple(i+16 for i in word)]+=c
        return tuple(pc.clean(d) for d in dst)

    @lru_cache(None)
    def upper(self,b,u,m):
        rows=self.cov(2-b,b,u,m)
        both=[]
        for s,dd in enumerate(rows):
            v=[sum(c*cl.qcoef(memo,k,self.gprobe,graph) for k,c in dd.items())
               for memo,graph in zip(self.mem,self.G.g)]
            v += [sum(c*x.get(k,0) for k,c in dd.items()) for x in self.z]
            ty='joined'+str(u);self.ps.rows[ty]={u:1}
            v += [cl.m4.wedge(a,self.ps.octads(ty,())[s]).get(m,0) if b==0 else 0 for a in self.m4]
            both.append(v)
        return both

    @lru_cache(None)
    def covm2(self,b,u,m):
        return self.cov(4-b,b,u,m)

    def field(self,symbol):
        @lru_cache(None)
        def value(b,u,m):
            return tuple(sum(c*symbol.get(k,0) for k,c in dd.items())
                         for dd in self.covm2(b,u,m))
        return value


def rank(mat):
    return p.exact_kernel({i:dict(enumerate(row)) for i,row in enumerate(mat)},len(mat[0]))[0]


def matrix_d(upper,coordinate):
    b,u,m=coordinate
    ans=[[F(0)]*13,[F(0)]*13]
    for j,c in p.LAM:
        if j>=16:
            h=j-16;v=u^(1<<min(h,15-h));co=c*pc.g(h,v).get(u,0)
            key=(b,v,m)
        elif j in m and b:
            q=tuple(k for k in m if k!=j)
            co=c*pc.sign((j,)+q)*(-1)**u.bit_count()
            key=(b-1,u,q)
        else:continue
        if co:
            for dst,src in zip(ans,upper(*key)):
                for i,x in enumerate(src):dst[i]+=co*x
    return ans


def main():
    weyl_checks=verify_weyl()
    docs=p.g.ROOT/'docs'
    receipt=docs/'scalar-superfield-pure-spinor-raw-n8-actual-image-20261201.json'
    imsha='8a745a0eb8a2b88c2c40d1506a8e33c340af39cee598a356ab1ba765979993ad'
    assert cl.rows_digest(receipt)==imsha
    im=json.loads(receipt.read_text())
    DD=[list(map(F,a[:-1])) for a in im['exact_image_and_field_rows']]
    assert rank(DD)==12
    J=Join()
    assert im['probes']==json.loads(json.dumps(J.panel[3]))
    poly=graph_polynomial(GRAPH,p.LAM,J.tbl)
    value=J.field(poly)
    candidates=[value(*k) for k in J.panel[3]]
    supports=[sum(bool(v[s]) for v in candidates) for s in (0,1)]
    assert len(poly)==8008 and supports==[27,27]
    support=sorted(poly)
    check=[(k,poly[k]) for k in (support[0],support[len(support)//2],support[-1])]
    assert all(reference(GRAPH,p.LAM,k,J.tbl)==c for k,c in check)
    print(f'graph sealed: {len(poly)} terms, product supports {supports}',file=sys.stderr,flush=True)
    residuals=[d_functional(value,*k) for k in J.panel[4]]
    upper3=[J.upper(*k) for k in J.panel[3]]
    upper4=[matrix_d(J.upper,k) for k in J.panel[4]]
    # Control in pinned conventions: both the previously sealed d2 primitive
    # and generic upper-slot field are expressed in precisely these coordinates.
    G=[0,1680,51,0,0,0,0,0,676,1260,0,-103219200,-107520]
    assert [sum(y*(a+b) for y,a,b in zip(G,*v)) for v in upper3]==[F(a[-1]) for a in im['exact_image_and_field_rows']]
    assert all(sum(y*(a+b) for y,a,b in zip(G,*v))==0 for v in upper4)
    # Do not discard any upper-slot column, closed or nonclosed.
    def join(U,V):return [[a+b for a,b in zip(*r)]+[sum(v)] for r,v in zip(U,V)]
    in3=join(upper3,candidates)
    in4=join(upper4,residuals)
    H=[([*d,*row]) for d,row in zip(DD,in3)]
    base=(rank([v[:-1] for v in H]),rank([v[:-1] for v in in4]))
    full=(rank(H),rank(in4))
    assert base[0]-12-base[1]==0
    physical=full[0]-12-full[1]
    assert physical in (0,1)
    witness=None
    if physical:
        _,k=p.exact_kernel({i:dict(enumerate(r)) for i,r in enumerate(in4)},14)
        for v in k:
            y=[sum(c*x for c,x in zip(v,r)) for r in in3]
            if rank([d+[x] for d,x in zip(DD,y)])==13:
                witness={'operator_coefficients':v,'closed_field':[str(x) for x in y]}
                break
        assert witness
    def pack(rows):return [[str(x) for x in r] for r in rows]
    col_labels=[*(f'X{i}' for i in range(1,9)), 'Z9','Z10','Z11','M672','M128','m2.graph1']
    print(json.dumps(dict(schema='raw-n8-m2-first-gamma-and-fixed-input-join-v1',
        actual_image_sha256=imsha,lambda_point=p.LAM,input_ratio=[1,1],graph=GRAPH,
        sparse_symbol_support=len(poly),two_product_coordinate_supports=supports,
        coefficient_crosschecks=check,weyl_antisymmetrization_checks=weyl_checks,
        joined_column_labels=col_labels,
        probes3=J.panel[3],probes4=J.panel[4],
        m2_two_products=pack(candidates),m2_two_closure_columns=pack(residuals),
        upper_two_products_Y3=[pack(v) for v in upper3],upper_two_products_d3=[pack(v) for v in upper4],
        joined3=pack(in3),joined4=pack(in4),
        upper_only_ranks=base,joined_ranks=full,physical_dimension=physical,
        physical_witness=witness),separators=(',',':')))


if __name__=='__main__':
    main()
