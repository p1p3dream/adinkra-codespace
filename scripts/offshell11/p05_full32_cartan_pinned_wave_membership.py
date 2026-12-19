#!/usr/bin/env python3
"""One compact pinned wave test via contracted, genuinely saturated gauge."""
from argparse import ArgumentParser
from collections import defaultdict
from contextlib import redirect_stdout
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from io import StringIO
from itertools import combinations_with_replacement
import json
from pathlib import Path
import resource
from time import monotonic

import p05_full32_cartan_pinned_contraction_map as M
import p05_full32_cartan_literal_radical_class as L

B,cl,ct=L.B,L.cl,L.ct
put,accum=M.put,M.accum
CAP=15_000_000
LIVE=2_000_000
SIG='c7e743bd'  # actual scalar order-two relative parameter normalization
RAD='6f5392cb'  # archived physical Cartan primitive

def memberfile(name,prefix):
    p=L.P05/f'p05_full32_cartan_{name}-20261203.json'
    b=p.read_bytes()
    h=sha256(b).hexdigest()
    assert h.startswith(prefix),(name,h)
    return json.loads(b),h

def normal(x):
    h=cl.pc.metric_signs()
    out={}
    for (r,u,m),v in x.items():
        for i,c in ct.OLD_POINT:
            if i<16 and 15-i in m:
                k=m.index(15-i)
                put(out,(r+1,u,m[:k]+m[k+1:]),-v*c*h[i]*(-1)**(k+u.bit_count()))
    return out

def count_one(r,n):
    # The same open gravitational orbit and stabilizer convention as the
    # literal radical receipt, with this ghost-two scalar's word length.
    w={cl.sum_weight(x+y) for x in combinations_with_replacement((24,31),2-r)
                        for y in combinations_with_replacement((0,7),r)}
    nword=15+r
    ex=cl.radical_masks(nword)
    basis=sorted({(u,m) for u in range(256) if u.bit_count()%2==(2-nword)%2
              for wt in w for m in ex.get(tuple(x+y for x,y in zip(wt,L.weights[u])),())})
    rows={}
    for s,c in enumerate(L.acts):
        for i,(u,m) in enumerate(basis):
            for (v,k,_),x in L.ac(c,u,m,None):
                put(rows.setdefault((s,v,k),{}),i,x)
            put(rows.setdefault((s,u,m),{}),i,2*((2-r)*c[2]+r*c[3]))
    rows={k:v for k,v in rows.items() if v}
    _,sol=cl.exact_kernel(rows,len(basis))
    enc=[{(r,*basis[i],None):F(c) for i,c in enumerate(v) if c} for v in sol]
    for g,c in L.products:
        if len(enc)==n:
            break
        da=any(sum(g.get((i,j),0) for j in (8,15)) for i in range(16))
        dr=any(sum(g.get((i,j),0) for j in (0,7)) for i in range(16))
        deg=(2-r)*da+r*dr
        if not deg:
            continue
        targets=[]
        for v in enc:
            for _ in range(deg+1):
                z={}
                for (r0,u,m,e),b in v.items():
                    for k,x in L.ac(c,u,m,e):
                        put(z,(r0,*k),b*x)
                v=z
            targets.append(v)
        _,ker=cl.exact_kernel(B.matrix(targets),len(enc))
        enc=[L.lin(v,enc) for v in ker]
    assert len(enc)==n,(r,n,len(enc),len(basis),len(sol))
    return [L.clean_x(x) for x in enc]


def sources():
    assert sha256(ct.ARCHIVE.read_bytes()).hexdigest()==ct.ARCHIVE_SHA
    assert sha256(L.FIXED.read_bytes()).hexdigest()==L.FIXED_SHA
    a=json.loads(ct.ARCHIVE.read_bytes())
    wave=json.loads(L.FIXED.read_bytes())['reconstruction']['reference_field']
    b,hb=memberfile('literal_radical_class',RAD)
    s,hs=memberfile('lorentz_scalar_parameter_order_two',SIG)
    old=ct.OLD_POINT
    A=[{(r,u,tuple(m)):F(c) for r,u,m,c in v} for v in a['gauge_evaluation_basis']]
    assert len(A)==16
    XX=[L.clean_x(x) for r in range(4) for x in L.coeff_eq(3,r,False)]
    keys=[(r,u,tuple(m)) for r,u,m in a['probes']]
    X=L.lin(L.solve(XX,{k:F(v) for k,v in zip(keys,wave) if F(v)},keys),XX)
    assert {k:X.get(k,0) for k in keys}=={k:F(v) for k,v in zip(keys,wave)}
    assert not ct.diff(X,old)
    Ab=[L.spec(2,v) for v in A]
    bcoeff=list(map(F,b['b_coefficients_in_transported_archived_gauge_basis']))
    x=L.lin([1,-1],[X,ct.diff(L.lin(bcoeff,A),old)])
    assert not L.spec(3,x) and x
    rank,ker=cl.exact_kernel(B.matrix(Ab),len(A))
    assert rank==10 and len(ker)==6
    I3=[ct.diff(L.lin(v,A),old) for v in ker]
    assert all(not L.spec(3,v) for v in I3)
    A1=[z for r,d in enumerate((2,1)) for z in count_one(r,d)]
    A1b=[L.spec(2,v) for v in A1]
    rank,Nu=cl.exact_kernel(B.matrix(A1b),len(A1))
    assert rank==2 and len(Nu)==1
    z=L.lin(Nu[0],A1)
    s0={(r,u,tuple(m)):F(v) for (r,u,m),v in s['evaluated_sigma']}
    ss=L.lin(L.solve(A1b,s0),A1)
    assert L.spec(2,ss)==s0 and not ct.diff(s0,ct.POINT)
    S=ct.diff(ss,old)
    Z=ct.diff(z,old)
    Y=normal(z)
    US=L.lin(list(map(F,s['first_order_coefficients'])),A)
    ST=L.lin([1,1],[normal(ss),ct.diff(US,old)])
    for v in [S,Z,Y,ST]:
        assert not L.spec(3,v)
    return [*I3,S,x,Z,Y,ST],dict(quadratic_count_one_kernel=1,quadratic_count_three_kernel=6,
           bank_order=['G'+str(i) for i in range(6)]+['d0 sigma_lift','X-d0 b_lift','d0 z','D z','D sigma_lift+d0 u_lift'],
           archive=ct.ARCHIVE_SHA,physical=L.FIXED_SHA,physical_primitive=hb,scalar_parameter=hs,
           supports=list(map(len,[*I3,S,x,Z,Y,ST])),
           no_replay_of_radical_homotopy=True)

MAP=cl.pc.label_maps()[:8]
SP=[[tuple(cl.pc.spinlift(s,u).items()) for u in range(256)] for s in MAP]

def coefficient_weights(f):
    return {k:(sum(i<16 for i in next(iter(col))),
              cl.sum_weight(next(iter(col)))) for k,col in f.columns.items() if len(k)==3}

def orbit(f):
    cw=coefficient_weights(f)
    pts=dict(ct.OLD_POINT)
    seeds={}
    for k,(r,w) in cw.items():
        z=sum(c*pts.get(i,0)*pts.get(j,0)*pts.get(l,0) for (i,j,l),c in f.columns[k].items())
        if z:
            seeds.setdefault((r,w),{})[k]=F(z)
    ops=[]
    for s in MAP:
        tx=[{16*(i//16)+j:c for j,c in s[i%16].items()} for i in range(32)]
        blocks={}
        for k in cw:
            derivative={}
            for abc,c in f.columns[k].items():
                for j,i in enumerate(abc):
                    for a,b in enumerate(tx):
                        if i in b:
                            put(derivative,tuple(sorted((*abc[:j],a,*abc[j+1:]))),c*b[i])
            u=f.ech.read(derivative)
            for l,v in u.items():
                if len(l)==3:
                    blocks.setdefault(l,{})[k]=v
        ops.append(blocks)

    # Only literal root words, with an echelon used to choose spanning words.
    bas=M.Echelon()
    nodes=[]
    raw=[]
    for node,v in sorted(seeds.items()):
        j=len(nodes)
        assert bas.insert(v,j) is None
        nodes.append((None,node))
        raw.append(v)
    for j,v in enumerate(raw):
        for g,op in enumerate(ops):
            w={}
            for k,c in v.items():
                accum(w,c,op.get(k,{}))
            if w and bas.insert(w,len(nodes)) is None:
                nodes.append((j,g))
                raw.append(w)
    assert len(nodes)==1408 and len(bas.rows)==1408
    return cw,nodes,bas

class Cap(Exception):
    pass

class Reader:
    def __init__(self,nodes,bank):
        self.nodes=nodes
        self.bank=bank
        self.work=0
        self.peak=0
        self.saved={}
        self.residue=[]
        self.limit_phase=None
        self.transpose_data=[cl.pc.transpose(a) for a in
                             [[dict(z) for z in s] for s in SP]]
        self.exterior_data=[cl.pc.transpose(s) for s in MAP]

    @lru_cache(maxsize=32000)
    def pre(self,s,u,m):
        return self.transpose_data[s][u],B.exterior(m,self.exterior_data[s])

    def charge(self,n,phase):
        if self.work+n>CAP:
            self.limit_phase=dict(phase=phase,charged=self.work,requested=n,cap=CAP)
            raise Cap
        self.work+=n

    @lru_cache(maxsize=80000)
    def site(self,j,u,m,r):
        src,k=self.nodes[j]
        if src is None:
            assert k[0]==r
            if tuple(a-b for a,b in zip(cl.sum_weight(m),L.weights[u]))!=k[1]:
                return (F(0),)*11
            self.charge(11,('seed coefficients',j))
            return tuple(v.get((r,u,m),F(0)) for v in self.bank)
        a,b=self.pre(k,u,m)
        self.charge(len(a)+len(b),('root-word transpose',j))
        d=[F(0)]*11
        for v,c in a.items():
            for i,x in enumerate(self.site(src,v,m,r)):
                if x:
                    d[i]+=c*x
        for n,c in b.items():
            for i,x in enumerate(self.site(src,u,n,r)):
                if x:
                    d[i]+=c*x
        return tuple(d)

    def evaluate(self,coeff,u,m,r):
        d=[F(0)]*11
        for j,z in coeff.items():
            self.charge(1,('evaluation functional',j))
            for i,x in enumerate(self.site(j,u,m,r)):
                if x:
                    d[i]+=x*z
        return tuple(d)

def target_rows(f,cw,nodes):
    con={1:{},6:{}}
    for k,(r,w) in cw.items():
        v=f.project({k:F(1)})
        for a,s in [(1,F(1)),(6,F(1,2))]:
            for t,c in f.contract(v,a,s).items():
                con[a].setdefault(t,{})[k]=c
    for a in con:
        con[a]={t:(next(iter({cw[k] for k in z})),nodes.read(z)) for t,z in con[a].items()}
    return con


def solve(f,doc):
    bank,profile=sources()
    doc.update(profile)
    cw,nodes,bas=orbit(f)
    doc.update(compact_coefficient_dual_orbit_rank=len(nodes),
               coefficient_dual_orbit_touches=bas.touches)
    con=target_rows(f,cw,bas)
    doc['full_contraction_coordinate_counts']={a:len(c) for a,c in con.items()}
    R=Reader(nodes,bank)
    cols=[]
    top=[]
    states=[]
    # Rows at weight 3 (eight cols), and leading weight-1 gauge (one col).
    # To form the order-zero contribution from the count-one gauge, use
    # k on D z plus ell on d0 z at the same literal target coordinate.
    for key,((r,w),ev) in con[1].items():
        for n in (1,3):
            if not 0<=n-r<=16:
                continue
            ex=cl.radical_masks(16-n+r)
            for u in range(256):
                if u.bit_count()%2!=(3-(16-n+r))%2:
                    continue
                for m in ex.get(tuple(x+y for x,y in zip(w,L.weights[u])),()):
                    states.append((n,len(ev),key,u,m,r,ev))
    states.sort(key=lambda a:a[:5])
    doc['fixed_weight_scalar_raw_readout_counts']={n:sum(a[0]==n for a in states) for n in (1,3)}
    low=M.Echelon()
    low_raw=[]
    meta=[]
    # Both potential poles, in order: the genuine ideal count-one
    # parameter and the denominator-cleared relative scalar field.
    try:
        for N,_,k,u,m,r,ev in states:
            if N!=1:
                break
            row=R.evaluate(ev,u,m,r)
            pair=(row[8],row[6])
            nn=len(low_raw)
            if low.insert({i:x for i,x in enumerate(pair) if x},nn) is None:
                low_raw.append(dict(site=(k,u,m),coefficients=list(map(str,pair))))
                if len(low_raw)==2:
                    break
        constraints={i:{j:F(c) for j,c in enumerate(rec['coefficients']) if F(c)}
                     for i,rec in enumerate(low_raw)}
        rank,freedom=cl.exact_kernel(constraints,2)
        doc.update(leading_pole_rank=rank,leading_pole_rows=low_raw,
                   allowed_pole_combinations=[list(map(str,row)) for row in freedom])
        span=M.Echelon()
        for N,_,k,u,m,r,ev in states:
            if N!=3:
                continue
            nr=R.evaluate(ev,u,m,r)
            row=list(nr[:6])
            if freedom:
                a,b=nr[9],nr[10]
                if k in con[6]:
                    ((re,we),ee)=con[6][k]
                    if re==r-2:
                        oo=R.evaluate(ee,u,m,re)
                        a+=oo[8]
                        b+=oo[6]
                row.extend(x*a+y*b for x,y in freedom)
            row.append(nr[7])
            rid=len(cols)
            if span.insert({i:x for i,x in enumerate(row) if x},rid) is not None:
                continue
            cols.append(row)
            meta.append((k,u,m))
            src={i:{j:v[i] for j,v in enumerate(cols) if v[i]}
                 for i in range(len(row)-1)}
            rk,ds=cl.exact_kernel(src,len(cols))
            det=next((d for d in ds if sum(x*v[-1] for x,v in zip(d,cols))),None)
            if det is not None:
                num=sum(x*v[-1] for x,v in zip(det,cols))
                take=[j for j,x in enumerate(det) if x]
                doc.update(decision='not in saturated kernel special fibre',
                           detector_rows=[meta[j] for j in take],
                           detector_coefficients=[str(det[j]) for j in take],
                           detector_joint_matrix=[[str(x) for x in cols[j]] for j in take],
                           detector_source_reads=[str(sum(x*v[i] for x,v in zip(det,cols))) for i in range(len(row)-1)],
                           detector_wave_read=str(num), evaluated_nonzero_rows=len(cols))
                break
    except Cap:
        doc['blocker']=R.limit_phase
    doc.update(site_transition_charges=R.work,site_cache=R.site.cache_info()._asdict())
    if 'decision' not in doc and 'blocker' not in doc:
        doc.update(decision='full reduced row system feasible',
                   full_nonzero_rows=len(cols),matrix_rows=[[str(x) for x in v] for v in cols],
                   matrix_coordinates=meta)

def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    a=ap.parse_args()
    assert not a.out.exists()
    t=monotonic()
    f=M.Coefficients()
    doc=dict(schema='p05-cartan-pinned-wave-membership-v1',work_cap=CAP)
    solve(f,doc)
    doc.update(elapsed_seconds=monotonic()-t,peak_rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    a.out.write_text(json.dumps(doc,sort_keys=True,indent=2)+'\n')

if __name__=='__main__':
    main()
