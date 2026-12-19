#!/usr/bin/env python3
"""Fixed-bank separating-row continuation for the count-seven r=1 source."""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from math import lcm
from pathlib import Path
from tempfile import TemporaryDirectory
from time import monotonic
import gzip
import json
import resource
import subprocess

import p05_full32_cartan_85_joint_constant_r2 as A

K,V,E,S,C,W,L,J,M,B,cl=A.K,A.V,A.E,A.S,A.C,A.W,A.L,A.J,A.M,A.B,A.cl
P=A.P
CARRY='7f668943913001c19bd1fcf4c38fdb26ad0098687614e78f02153410803cd2af'
put,accum=M.put,M.accum
LIVE=2_000_000

def save(doc,out):
    K.commit(out,doc)

def reconstruct(exe,meter,doc,out):
    meter.part='trace_first_reconstruction'
    r,g,n=1,3,7
    a=g-r
    keys,meta=A.chart(g,n,r,meter)
    assert (len(keys),meta['ambient'],meta['Cartan'],meta['ideal'])==(15703,51,18,33)
    rows=defaultdict(dict)
    for k,(rr,ss,sa,sr) in enumerate(L.acts):
        cc=int(2*(a*sa+r*sr))
        ext={m:B.exterior(m,rr) for m in {m for u,m in keys}}
        meter.inc(sum(len(ss[u])+len(ext[m])+bool(cc) for u,m in keys))
        for i,(u,m) in enumerate(keys):
            for v,c in ss[u].items():
                put(rows[k,v,m],i,int(c))
            for v,c in ext[m].items():
                put(rows[k,u,v],i,2*c)
            if cc:
                put(rows[k,u,m],i,cc)
    rows=sorted((q for q in rows.values() if q),key=len)
    mod=65521
    free,values=K.modker(rows,len(keys),exe,mod)
    assert len(free)==94
    for p in (65537,65497,65479,None):
        try:
            bank=[]
            for v in values:
                q={i:K.small_recon(x,mod) for i,x in v.items()}
                h=lcm(*(a.denominator for a in q.values()))
                cols={i:int(c*h) for i,c in q.items()}
                if any(sum(c*cols.get(i,0) for i,c in r.items()) for r in rows):
                    raise ValueError
                bank.append({keys[i]:v for i,v in cols.items() if v})
            break
        except ValueError:
            if p is None:
                raise S.Bound(('exact stabilizer reconstruction',len(bank),mod))
            ff,vv=K.modker(rows,len(keys),exe,p)
            assert ff==free
            inv=pow(mod,-1,p)
            values=[{i:x.get(i,0)+mod*((y.get(i,0)-x.get(i,0))*inv%p)
                     for i in x.keys()|y.keys()} for x,y in zip(values,vv)]
            mod*=p
    meta.update(exact_stabilizer_vectors=len(bank),literal_rows=len(rows),
                literal_stabilizer_nnz=sum(map(len,rows)),exact_stabilizer_verification_term_upper=94*sum(map(len,rows)),
                stabilizer_modulus=mod,normalized_free_coordinates=list(free),
                trace_first_reconstruction_against_previous_count_only=True,
                fixed_basis_column_supports=list(map(len,bank)))
    assert len(bank)==94 and sum(map(len,bank))<LIVE
    bp=out.with_name(out.stem+'-stabilizer.json.gz')
    # Do not start any transpose work until the literal fixed bank is durable.
    bp_hash=K.pstore(bp,[{(1,*k):v for k,v in col.items()} for col in bank],meta)
    doc.update(fixed_stabilizer_bank=dict(file=bp.name,sha256=bp_hash,**meta),
               stage='fixed_stabilizer_bank_bound')
    save(doc,out)
    return bank

def index_bank(bank,meter):
    meter.part='fixed_site_index'
    index={}
    for j,col in enumerate(bank):
        meter.inc(len(col))
        for k,c in col.items():
            index.setdefault(k,[]).append((j,c))
    return index

def roots_cached(r=1):
    a=3-r
    z=[]
    for i,(g,(rad,spin)) in enumerate(L.products):
        n=a*any(sum(g.get((i,j),0) for j in (8,15)) for i in range(16))+r*any(
            sum(g.get((i,j),0) for j in (0,7)) for i in range(16))
        if n:
            z.append((n+1,i,rad,spin))
    return sorted(z,key=lambda x:x[:2])

def cut(bank,index,meter,doc,out,r=1,goal=61):
    meter.part='fixed_transpose_root_rows'
    order=sorted(range(len(bank)),key=lambda i:(len(bank[i]),i))
    global_rows=[]
    lit=[]
    stats=[]
    for steps,ri,rad,spin in roots_cached(r):
        if len(global_rows)==goal:
            break
        meter.stage=('fixed root arc',ri,steps,len(global_rows))
        radT=cl.pc.transpose(rad)
        spinT=cl.pc.transpose(spin)
        saved={}
        live=0
        max_live=0
        nforward=ntranspose=0
        rank0=len(global_rows)
        @lru_cache(maxsize=65536)
        def ext(m,back):
            return tuple(B.exterior(m,radT if back else rad).items())
        def power(x,back):
            for p in range(steps):
                v={}
                for (u,m),c in x.items():
                    a=(spinT if back else spin)[u]
                    b=ext(m,back)
                    meter.inc(len(a)+len(b))
                    for q,d in a.items():
                        put(v,(q,m),int(d)*c)
                    for q,d in b:
                        put(v,(u,q),2*d*c)
                if len(v)+len(x)+live>LIVE:
                    raise S.Bound(('live root support',ri,p,len(v),len(x),live,LIVE))
                x=v
            return x
        def forward(j):
            nonlocal live,max_live,nforward
            if j not in saved:
                v=power(bank[j],False)
                live+=len(v)
                max_live=max(max_live,live)
                nforward+=1
                saved[j]=v
            return saved[j]
        def rtrow(k):
            nonlocal ntranspose
            out={}
            z=power({k:1},True)
            ntranspose+=1
            for k0,c in z.items():
                q=index.get(k0,())
                meter.inc(len(q))
                for j,b in q:
                    put(out,j,c*b)
            return out,len(z)
        def gcol(j):
            return {i:r[j] for i,r in enumerate(global_rows) if j in r}
        prev=[]
        ge=M.Echelon()
        for j in order:
            # On the already visited fixed columns, every output row
            # satisfies the projected constraints. If the next coordinate
            # is free there is no new condition. Otherwise its exact linear
            # dependency yields a single sparse forward residual.
            meter.stage=('fixed root column',ri,steps,j,len(prev),len(global_rows))
            v=gcol(j)
            dep=ge.insert(v,j)
            if dep is not None:
                u={}
                for k,c in dep.items():
                    z=forward(k)
                    meter.inc(len(z))
                    accum(u,c,z)
                if u:
                    q=next(iter(u))
                    row,w=rtrow(q)
                    # This is a literal forward/transpose equality in the
                    # new coordinate and every fixed column in the residual.
                    for k in dep:
                        assert row.get(k,0)==forward(k).get(q,0)
                    assert sum(c*row.get(k,0) for k,c in dep.items())==u[q]
                    # An exact violated column dependency proves true row gain.
                    global_rows.append(row)
                    prev0=prev+[j]
                    ge=M.Echelon()
                    for k in prev0:
                        d=ge.insert(gcol(k),k)
                    assert d is None
                    lit.append(dict(root=ri,power=steps,coordinate=q,forward_column=j,
                                   checked_forward_value=str(forward(j).get(q,0)),
                                   transpose_support=w,violated_dependency=M.packed(dep),
                                   fixed_bank_row=M.packed(row)))
                    doc.update(global_root_rank=len(lit),remaining_stabilizer_dimension=len(bank)-len(lit),
                               root_pivot_rows=lit,cost_by_stage=dict(meter.buckets),
                               active_root_progress=dict(root=ri,forward_images=nforward,
                                   transpose_rows=ntranspose,retained_forward_support=live))
                    save(doc,out)
                    if len(lit)==goal:
                        break
            prev.append(j)
        stats.append(dict(root=ri,power=steps,forward_images=nforward,transpose_rows=ntranspose,
                          rank_gain=len(global_rows)-rank0,forward_support_peak=max_live))
        doc.update(root_arc_statistics=stats,cost_by_stage=dict(meter.buckets))
        save(doc,out)
    assert len(global_rows)==goal,len(global_rows)
    rk,ker=cl.exact_kernel(dict(enumerate(global_rows)),len(bank))
    assert (rk,len(ker))==(goal,len(bank)-goal)
    return global_rows,ker

def finish(bank,rootrows,rootker,meter,doc,out):
    # Read the coefficient contraction through the fixed bank. On its
    # 33-dimensional exact root kernel every value is genuinely global.
    meter.part='contraction_rows_on_fixed_root_kernel'
    meter.stage='five coefficient contraction rows'
    f=M.Coefficients()
    cw,nodes,orb=W.orbit(f)
    con=W.target_rows(f,cw,orb)[1]
    fixed=[{(1,*k):c for k,c in v.items()} for v in bank]
    R=A.CheckedReader(nodes,fixed,meter)
    exact_rows=[]
    p=M.Echelon()
    lit=[]
    ker=[{i:v for i,v in enumerate(z) if v} for z in rootker]
    for k,u,m,r,ev in J.rows(con,7,1):
        a=R.ev(ev,u,m,r)
        r0={}
        for i,z in enumerate(ker):
            meter.inc(len(z))
            x=sum(a[j]*q for j,q in z.items())
            if x:
                r0[i]=x
        if p.insert(r0,len(lit)) is not None:
            continue
        exact_rows.append({i:c for i,c in enumerate(a) if c})
        lit.append(dict(coordinate=(k,u,m),fixed_bank_row=M.packed(exact_rows[-1]),
                        on_root_kernel=M.packed(r0)))
        doc.update(coefficient_contraction_rows=lit,coefficient_contraction_rank=len(lit),
                   cost_by_stage=dict(meter.buckets))
        save(doc,out)
        if len(lit)==5:
            break
    assert len(lit)==5
    rank,N=cl.exact_kernel(dict(enumerate(rootrows+exact_rows)),94)
    assert (rank,len(N))==(66,28)
    doc['final_coordinate_kernel']=N
    save(doc,out)
    meter.part='one_final_expansion'
    cols=[]
    peak=0
    for i,x in enumerate(N):
        meter.stage=('final expansion',i)
        z={}
        for j,c in enumerate(x):
            if c:
                meter.inc(len(bank[j]))
                accum(z,c,bank[j])
        assert z
        peak+=len(z)
        assert peak<LIVE
        cols.append({(1,*k):v for k,v in z.items()})
    bind=dict(ghost=3,count=7,r=1,ideal=33,coefficient_kernel=28,contraction_rank=5,
              root_rank=61,basis_work=meter.work,cost_by_stage=dict(meter.buckets),
              fixed_bank_receipt=doc['fixed_stabilizer_bank']['sha256'])
    path=out.with_name('p05_full32_cartan_85_fixed_n7r1-20261204-source-r1.json.gz')
    h=K.pstore(path,cols,bind)
    doc.update(ordered_source_bank=dict(file=path.name,sha256=h,columns=28),
               stage='fixed_bank_source_complete',cost_by_stage=dict(meter.buckets))
    save(doc,out)
    return path,h

def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    a=ap.parse_args()
    assert not a.out.exists()
    t=monotonic()
    carry=E.hash_check('p05_full32_cartan_85_joint_constant_r2-20261204.json',CARRY)
    assert len(carry['rows'])==37 and carry['linear_comparison']['rank']==28
    E.hash_check('p05_full32_cartan_85_joint_constant_r3-20261204.json',A.BASE)
    meter=A.LiveMeter()
    doc=dict(schema='p05-85-fixed-n7r1-transpose-source-v1',prior_dense_cap_receipt=CARRY,
             stage='trace_first_reconstruction',global_root_rank=0,budget=K.CAP,
             old_37_rows_not_replayed=True,target_rows_added=0)
    save(doc,a.out)
    try:
        with TemporaryDirectory(prefix='p05-85-fixed-n7r1-') as td:
            exe=str(Path(td)/'kernel')
            subprocess.run(['c++','-O3','-std=c++17',str(
                Path(__file__).with_name('p05_cartan_sparse_mod_kernel.cpp')),'-o',exe],check=True)
            f=reconstruct(exe,meter,doc,a.out)
        index=index_bank(f,meter)
        orbit,ker=cut(f,index,meter,doc,a.out)
        finish(f,orbit,ker,meter,doc,a.out)
    except (S.Bound,C.Stop,subprocess.TimeoutExpired) as e:
        doc.update(measured_blocker=e.args,stage='cap_or_construction_stop')
    doc.update(elapsed=monotonic()-t,peak_rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
               cost_by_stage=dict(meter.buckets),metered_total=meter.work)
    save(doc,a.out)
if __name__=='__main__':
    main()
