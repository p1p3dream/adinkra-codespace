#!/usr/bin/env python3
"""Trace-first (7,1) and exact continuation of the 85 constant r=2 block."""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from itertools import combinations_with_replacement
from math import gcd,lcm
from pathlib import Path
from tempfile import TemporaryDirectory
from time import monotonic
import gzip
import json
import resource
import subprocess

import p05_full32_cartan_85_joint_constant_r3 as Q

K,V,LC,P,E,S,C,W,L,J,M,B,cl=Q.K,Q.V,Q.LC,Q.P,Q.E,Q.S,Q.C,Q.W,Q.L,Q.J,Q.M,Q.B,Q.cl
BASE='e89300379049e06f49a158a283d41771feba0ac3a0c98c5e361a42e3413dadbf'
N7R2='dbdbde48783710ef431b1d7644a8caf65979f54cb11643e2f1f7990b03a80a6a'
B7R2='p05_full32_cartan_85_direct_n7r2-20261204-source-r2.json.gz'
put,accum=M.put,M.accum

class LiveMeter(S.Meter):
    def __init__(self):
        super().__init__()
        self.part='preflight'
        self.buckets=defaultdict(int)
    def inc(self,n=1):
        super().inc(n)
        self.buckets[self.part]+=n

def chart(g,n,r,meter):
    a=g-r
    k=16-n+r
    wt={cl.sum_weight(x+y) for x in combinations_with_replacement((24,31),a)
                         for y in combinations_with_replacement((0,7),r)}
    ex=cl.radical_masks(k)
    raw=sorted({(u,m) for u in range(256) if u.bit_count()%2==(g-k)%2 for w in wt
                  for m in ex.get(tuple(a+b for a,b in zip(w,L.weights[u])),())})
    keys=[(u,m) for u,m in raw if not L.spec(g,{(r,u,m):1})]
    dims=K.dim(g,n,r)
    return keys,dict(ghost=g,count=n,r=r,ambient=dims[0],Cartan=dims[1],
                     ideal=dims[0]-dims[1],raw_weight_coordinates=len(raw),
                     trace_zero_coordinates=len(keys))

def prim(z):
    if not z:
        return z
    d=gcd(*z.values())
    if d>1:
        return {k:c//d for k,c in z.items()}
    return z

def global_ideal(g,n,r,keys,meta,exe,meter,checkpoint):
    meter.stage=('trace-first stabilizer',g,n,r)
    a=g-r
    rows=defaultdict(dict)
    for z,(rad,spin,sa,sr) in enumerate(L.acts):
        ext={m:B.exterior(m,rad) for m in {m for u,m in keys}}
        cc=int(2*(a*sa+r*sr))
        meter.inc(sum(len(spin[u])+len(ext[m])+bool(cc) for u,m in keys))
        for i,(u,m) in enumerate(keys):
            for v,c in spin[u].items():
                put(rows[z,v,m],i,int(c))
            for v,c in ext[m].items():
                put(rows[z,u,v],i,2*c)
            if cc:
                put(rows[z,u,m],i,cc)
    pp=65521
    values=sorted((v for v in rows.values() if v),key=len)
    free,results=K.modker(values,len(keys),exe,pp)
    meta.update(stabilizer_rows=len(values),modular_stabilizer_nullity=len(free),
                literal_stabilizer_nnz=sum(map(len,values)))
    checkpoint(meta)
    ans=[]
    for p in (65537,65497,65479,None):
        try:
            ans=[]
            for u in results:
                v={i:K.small_recon(c,pp) for i,c in u.items()}
                denom=lcm(*(c.denominator for c in v.values()))
                w={i:int(c*denom) for i,c in v.items()}
                if any(sum(c*w.get(j,0) for j,c in row.items()) for row in values):
                    raise ValueError
                ans.append({keys[i]:v for i,v in w.items() if v})
            break
        except ValueError:
            if p is None:
                raise S.Bound(dict(stage=meter.stage,reason='rational reconstruction',
                    charts=meta,verified_stabilizer_columns=len(ans),modulus=pp))
            ff,ww=K.modker(values,len(keys),exe,p)
            assert ff==free
            k=pow(pp,-1,p)
            results=[{j:a.get(j,0)+pp*((b.get(j,0)-a.get(j,0))*k%p) for j in a.keys()|b.keys()}
                      for a,b in zip(results,ww)]
            pp*=p
    assert len(ans)==len(free)
    meta.update(exact_stabilizer_nullity=len(ans),stabilizer_modulus=pp,
                exact_stabilizer_dot_term_upper=meta['literal_stabilizer_nnz']*len(ans))
    checkpoint(meta)
    ideal=meta['ideal']
    choices=[]
    for i,(op,(rad,spin)) in enumerate(L.products):
        n0=any(sum(op.get((i,j),0) for j in (8,15)) for i in range(16))
        n1=any(sum(op.get((i,j),0) for j in (0,7)) for i in range(16))
        d=1+a*n0+r*n1
        if d>1:
            choices.append((d,i,rad,spin))
    cuts=[]
    for d,i,rad,spin in sorted(choices,key=lambda a:a[:2]):
        if len(ans)==ideal:
            break
        meter.stage=('separating root rows',g,n,r,i,len(ans))
        rt=cl.pc.transpose(rad)
        st=cl.pc.transpose(spin)
        @lru_cache(maxsize=24000)
        def wedge(m,back):
            return tuple(B.exterior(m,rt if back else rad).items())
        def power(x,back):
            for _ in range(d):
                out={}
                for (u,m),v in x.items():
                    s=(st if back else spin)[u]
                    ee=wedge(m,back)
                    meter.inc(len(s)+len(ee))
                    for b,c in s.items():
                        put(out,(b,m),int(c)*v)
                    for b,c in ee:
                        put(out,(u,b),2*int(c)*v)
                x=out
            return x
        todo=ans.copy()
        accepted=[]
        original=len(todo)
        count=0
        while todo and len(todo)+len(accepted)>ideal:
            v=todo.pop()
            y=power(v,False)
            if not y:
                accepted.append(v)
                continue
            k=next(iter(y))
            z=power({k:1},True)
            def dot(x):
                meter.inc(len(z))
                return sum(c*x.get(s,0) for s,c in z.items())
            p=dot(v)
            assert p and p==y[k]
            for j,x in enumerate(todo):
                h=dot(x)
                if h:
                    a,b=F(h,p).as_integer_ratio()
                    meter.inc(len(v)+len(x))
                    x={k:b*c for k,c in x.items()}
                    accum(x,-a,v)
                    todo[j]=prim(x)
            count+=1
        ans=accepted+todo
        cuts.append((i,d,original,len(ans),count,meter.work))
        meta['root_cuts']=cuts.copy()
        checkpoint(meta)
    assert len(ans)==ideal,(g,n,r,len(ans),ideal)
    assert all(len(v) for v in ans)
    columns=[{(r,u,m):c for (u,m),c in v.items()} for v in ans]
    assert all(not L.spec(g,v) for v in columns)
    return columns,meta

class CheckedReader(J.Reader):
    def __init__(self,nodes,co,meter):
        super().__init__(nodes,co)
        self.meter=meter
    def inc(self,n):
        self.meter.inc(n)
        super().inc(n)

def kernel_source(f,cw,nodes,orb,bank,meter):
    meter.stage='literal contraction rank on new (7,1) ideal bank'
    con=W.target_rows(f,cw,orb)[1]
    expected=J.icoeff(7,1)
    need=len(bank)-expected
    assert (len(bank),need,expected)==(33,5,28)
    R=CheckedReader(nodes,bank,meter)
    piv=M.Echelon()
    eq=[]
    for k,u,m,r,v in J.rows(con,7,1):
        J.pivot_save(eq,piv,R.ev(v,u,m,r),(k,u,m))
        if len(eq)==need:
            break
    mat={i:{j:F(c) for j,c in enumerate(y) if F(c)} for i,(_,y) in enumerate(eq)}
    rn,ker=cl.exact_kernel(mat,len(bank))
    assert rn==need and len(ker)==expected
    return [L.lin(v,bank) for v in ker],dict(expected_kernel=expected,exact_rank=rn,pivot_rows=eq)

def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    ap.add_argument('--reuse-source-bank',type=Path)
    ap.add_argument('--reuse-source-hash')
    ap.add_argument('--prior-metered-total',type=int,default=0)
    a=ap.parse_args()
    assert bool(a.reuse_source_bank)==bool(a.reuse_source_hash)
    assert (a.prior_metered_total>0)==bool(a.reuse_source_bank)
    assert not a.out.exists()
    ts=monotonic()
    old=E.hash_check('p05_full32_cartan_85_joint_constant_r3-20261204.json',BASE)
    assert len(old['rows'])==37 and old['linear_comparison']['rank']==old['linear_comparison']['augmented_rank']==28
    assert old['ordered_count7_r2_bank']==N7R2
    earlier=E.hash_check('p05_full32_cartan_85_joint_laurent_completion-20261204.json',old['original_receipt'])
    bank5=LC.bank(E.hash_check('p05_full32_cartan_85_joint_disjoint_constant-20261204.json',earlier['original_receipt']))
    p7=(P/B7R2).read_bytes()
    assert sha256(p7).hexdigest()==N7R2
    bank72=[{(r,u,tuple(m)):F(v) for (r,u,m),v in row}
            for row in json.loads(gzip.decompress(p7))['columns']]
    assert len(bank72)==12
    ids=list(map(tuple,old['column_ids']))
    assert len(ids)==125
    labels5=[(5,r,i) for r,cols in sorted(bank5.items()) for i in range(len(cols))]
    labels7=[(7,1,i) for i in range(28)]+[(7,2,i) for i in range(12)]
    pl=[('pole',0),('pole',1)]
    proven=[x for x in ids if x not in labels5+labels7+pl]
    doc=dict(schema='p05-85-constant-r2-cumulative-augmentation-v1',original_receipt=BASE,
        rows=old['rows'].copy(),column_ids=ids,completed_blocks=old['completed_blocks'].copy(),
        available_count7_r2_bank=N7R2,count7_r2_rebuilt=False,constant_r2_source_coordinates=labels5+labels7+pl,
        proved_zero_ids=proven,source_basis_checkpoints={},gate_decided=False,
        linear_comparison=old['linear_comparison'])
    K.commit(a.out,doc)
    mt=LiveMeter()
    if a.prior_metered_total:
        mt.part='fixed_source_work_already_used'
        mt.inc(a.prior_metered_total)
    try:
        src,smeta=chart(3,7,1,mt)
        trg,tmeta=chart(4,5,2,mt)
        assert smeta['ideal']==33 and tmeta['ideal']==32
        doc.update(source_preflight=smeta,target_preflight=tmeta)
        K.commit(a.out,doc)
        def checkpoint(which,meta):
            doc[which]=meta
            doc['cost_by_stage']=dict(mt.buckets)
            K.commit(a.out,doc)
        with TemporaryDirectory(prefix='p05-85-r2-') as td:
            exe=str(Path(td)/'kernel')
            subprocess.run(['c++','-O3','-std=c++17',str(
                Path(__file__).with_name('p05_cartan_sparse_mod_kernel.cpp')),'-o',exe],check=True)
            f=M.Coefficients()
            cw,nodes,orb=W.orbit(f)
            if a.reuse_source_bank:
                bp=a.reuse_source_bank.read_bytes()
                assert sha256(bp).hexdigest()==a.reuse_source_hash
                r0=json.loads(gzip.decompress(bp))
                bind=r0['binding']
                assert bind['coefficient_kernel']==28 and bind['root_rank']==61 and bind['contraction_rank']==5
                assert bind['basis_work']==a.prior_metered_total
                bank71=[{(r,u,tuple(m)):F(v) for (r,u,m),v in row} for row in r0['columns']]
                assert len(bank71)==28 and all(r==1 and 17-len(m)==7 for v in bank71 for r,u,m in v)
                smeta['reused_exact_bank']=bind
                doc['source_basis_checkpoints']['count7_r1']=dict(file=a.reuse_source_bank.name,
                       sha256=a.reuse_source_hash,metadata=bind)
                doc['count7_r1_rebuilt']=False
            else:
                mt.part='new_source_basis'
                bank71,smeta=global_ideal(3,7,1,src,smeta,exe,mt,lambda m:checkpoint('source_preflight',m))
                bank71,cm=kernel_source(f,cw,nodes,orb,bank71,mt)
                assert len(bank71)==28
                smeta['contraction']=cm
                bpath=a.out.with_name(a.out.stem+'-source-r1.json.gz')
                bh=K.pstore(bpath,bank71,smeta)
                doc['source_basis_checkpoints']['count7_r1']=dict(file=bpath.name,sha256=bh,metadata=smeta)
            checkpoint('source_preflight',smeta)
            mt.part='new_target_basis'
            target,tmeta=global_ideal(4,5,2,trg,tmeta,exe,mt,lambda m:checkpoint('target_preflight',m))
        assert len(target)==32
        piv=M.Echelon()
        sites=[]
        for k,v in B.matrix(target).items():
            if piv.insert(v,len(sites)) is None:
                sites.append(k)
                if len(sites)==len(target):
                    break
        assert len(sites)==32
        doc.update(target_basis_meta=tmeta,target_evaluation_sites=sites)
        K.commit(a.out,doc)
        mt.part='equation_row_contractions'
        po=E.hash_check('p05_full32_cartan_85_joint_poles-20261204.json',K.POLE)
        wb,wbind=C.stored_wave()
        _,pp,_=J.poles()
        tail=[L.lin(v,pp) for v in po['exact_negative_parameter_kernel']]
        known=[x for r,cols in sorted(bank5.items()) for x in cols]
        co=known+tail+[wb]
        b7=bank71+bank72
        h=K.actual_h_functionals(f,cw,orb)
        rd=CheckedReader(nodes,co,mt)
        normal=list(map(W.normal,co))
        op=V.compiler(mt)
        for r,u,m in sites:
            mt.stage=('constant target row',len(doc['rows']),r,u,m)
            assert r==2 and len(m)==13
            d0,d1=op(u,m,r)
            sr0=V.pre_d(d0,0)
            sr1=V.pre_d(d1,0)
            sr2=V.pre_d(d1,1)
            H0,H1,H2=[[F(0)]*37 for _ in range(3)]
            for rr,res in ((sr0,H0),(sr1,H1),(sr2,H2)):
                for (r0,u0,m0),c in rr.items():
                    wt=tuple(x-y for x,y in zip(cl.sum_weight(m0),L.weights[u0]))
                    for j,x in enumerate(rd.ev(h.get((r0-2,wt),{}),u0,m0,r0-2)):
                        res[j]+=c*x
            def read(rows,j):
                return sum(c*normal[j].get((r,u,C.mask_word(m)),0) for (r,u,m),c in rows.items())
            row={}
            for j,k in enumerate(labels5):
                row[k]=sum(c*known[j].get(q,0) for q,c in sr0.items())+read(d1,j)-H1[j]
            sz={k:v for k,v in sr1.items() if k[0] in (1,2) and k[0]+16-len(k[2])==7}
            mt.inc(len(sz)*len(b7))
            for k,v in zip(labels7,b7):
                row[k]=sum(c*v.get(x,0) for x,c in sz.items())
            for i0 in range(2):
                j=34+i0
                row[('pole',i0)]=H0[j]-read(d0,j)+H2[j]
            yy=read(d0,36)-H0[36]-H2[36]
            assert len(row)==76
            doc['rows'].append(dict(target_coordinate=(5,r,u,m),
                      nonzero_left=[(k,str(row[k])) for k in ids if row.get(k)],
                      absent_by_proved_degree=proven,evaluated_left_columns=76,target=str(yy)))
            mat=[]
            for row in doc['rows']:
                z={tuple(k):v for k,v in row['nonzero_left']}
                mat.append([z.get(i,'0') for i in ids]+[row['target']])
            cmp=K.kernel_ids(mat,ids)
            doc['linear_comparison']=cmp
            doc['cost_by_stage']=dict(mt.buckets)
            if cmp['rank']<cmp['augmented_rank']:
                left={i:{j:F(row[i]) for j,row in enumerate(mat) if F(row[i])}
                      for i in range(len(ids))}
                _,ker=cl.exact_kernel(left,len(mat))
                v=next(w for w in ker if sum(c*F(row[-1]) for c,row in zip(w,mat)))
                dots=[sum(c*F(row[i]) for c,row in zip(v,mat)) for i in range(126)]
                assert not any(dots[:-1]) and dots[-1]
                doc.update(gate_decided=True,separator=dict(coefficients=v,target=str(dots[-1]),all_125_columns=True))
            K.commit(a.out,doc)
            if doc['gate_decided']:
                break
        if len(doc['rows'])==69:
            doc['completed_blocks'].append(dict(total_count=5,lambda_radical_degree=2,independent_rows=32,
                                               target_basis_meta=tmeta))
        if not doc['gate_decided']:
            doc['next_missing_bank']='count-seven radical-lambda-degree-zero, 15 columns, for constant r=1 and r=0'
    except (S.Bound,C.Stop,subprocess.TimeoutExpired) as ex:
        doc['measured_blocker']=list(ex.args)
    doc.update(elapsed=monotonic()-ts,peak_rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
               cost_by_stage=dict(mt.buckets),metered_total=mt.work,
               old_37_rows_never_replayed=True,no_metric=True)
    K.commit(a.out,doc)

if __name__=='__main__':
    main()
