#!/usr/bin/env python3
"""Append the constant-order r_lambda=4 block, using only the two saved banks."""
from argparse import ArgumentParser
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
from time import monotonic
import gzip
import json
import resource
import subprocess

import p05_full32_cartan_85_joint_low_augmentation as K

S,C,W,L,B,cl,ct,M,E,J=K.S,K.C,K.W,K.L,K.B,K.cl,K.ct,K.M,K.E,K.J
P=K.P
BASE='8b6ecbe4f7b7b443476b6948f9b1403cbccc93734c36832abfad328368b1d00f'
PRICE='65de8e54407863d50f140115b0657ec850c5fb409f69bbaf624a35386f0379ce'
put,accum=M.put,M.accum

def compiler(meter):
    p,full,tan=S.tangent()
    src,_=E.matrix()
    groups=[]
    for a,b,v,t,n in src:
        if b!=9:
            continue
        X=[]
        for k in (0,1):
            mat={(i,j):-x for r,i,j,x in v if r==k}
            vec=S.act_vec(mat,p)
            q=tan.read(vec)
            c=S.combine(full,q)
            assert S.act_vec(c,p)==vec
            X.append((mat,vec,q,c))
        groups.append((a,n,X,t))

    def pck(x):
        return tuple(sorted(x.items()))

    @lru_cache(maxsize=32000)
    def th(c,u,m,r):
        T=S.combine(L.gs,{i:x for i,x in c if i<36})
        a=[{} for _ in range(16)]
        for (i,j),x in T.items():
            a[j][i]=x
        out={}
        for v in range(256):
            x=cl.pc.spinlift(a,v).get(u,0)
            if x:
                put(out,(v,m),x)
        for q0,c0 in B.exterior(C.mask_word(m),cl.pc.transpose(a)).items():
            put(out,(u,sum(1<<j for j in q0)),c0)
        w=dict(c)
        put(out,(u,m),(4-r)*w.get(36,0)+r*w.get(37,0))
        meter.inc(len(out))
        return out

    @lru_cache(maxsize=32000)
    def rt(a,order,u,m):
        out={}
        for (q,i,j),v in groups[a][-1].items():
            for p0,x,z,c in E.r_pre(i,u,m):
                for p1,y,l,d in E.r_pre(j,x,z):
                    if q+p0+p1==order:
                        put(out,(y,l),v*c*d)
                    meter.inc()
        return out

    def square(a,p,q,u,m,r):
        _,_,X,_=groups[a]
        _,uv,Uc,_=X[p]
        Vm,_,Vc,Vcm=X[q]
        diff=S.act_vec(Vm,uv)
        accum(diff,-1,S.act_vec(Vcm,uv))
        k=tan.read(diff)
        assert S.act_vec(S.combine(full,k),dict(ct.OLD_POINT))==diff
        U,V=pck(Uc),pck(Vc)
        out=th(pck(k),u,m,r).copy()
        for (v,n),c in th(V,u,m,r).items():
            x=th(U,v,n,r)
            y=rt(a,p,v,n)
            meter.inc(len(x)+len(y))
            accum(out,c,x)
            accum(out,c,y)
        for (v,n),c in rt(a,q,u,m).items():
            x=th(U,v,n,r)
            y=rt(a,p,v,n)
            meter.inc(len(x)+len(y))
            accum(out,c,x)
            accum(out,c,y)
        return out

    def row(u,word,r,output_count=5,include_positive=False):
        m=sum(1<<j for j in word)
        f0={(r,u,m):F(-13)}
        f1={}
        fp={}
        for a,n,X,ts in groups:
            for r0 in range(r,max(r,min(4,r+2))+1):
                for k,c in square(a,0,0,u,m,r0).items():
                    put(f1,(r0,*k),-4*c/n)
            for rr in range(max(0,r-1),min(4,r+1)+1):
                for p,q in ((0,1),(1,0)):
                    for k,c in square(a,p,q,u,m,rr).items():
                        put(f0,(rr,*k),-4*c/n)
            if include_positive:
                for rr in range(max(0,r-2),r+1):
                    for k,c in square(a,1,1,u,m,rr).items():
                        put(fp,(rr,*k),-4*c/n)
        def select(x,count):
            return {k:c for k,c in x.items() if k[0]+16-k[2].bit_count()==count
                    and k[1].bit_count()%2==(4-k[2].bit_count())%2}
        old=(select(f0,output_count),select(f1,output_count+2))
        return (*old,select(fp,output_count-2)) if include_positive else old
    return row

def pre_d(y,order):
    out={}
    for (r,u,m),c in y.items():
        for i,x in ct.OLD_POINT:
            for q,v,n,d in E.r_pre(i,u,m):
                if q==order and 0<=r-int(i<16)<=3:
                    put(out,(r-int(i<16),v,C.mask_word(n)),c*x*d)
    return out

def bins(j,price):
    def states(x):
        n,r=x['count'],x['radical_lambda_degree']
        for q in {n,x['reflected_count']}:
            yield q,r
            if r<2:
                yield q+2,r+2
    def out(x):
        for n,r in states(x):
            for q,t in [(n,r),(n,r+1),(n+2,r+1)]:
                for nn,tt in [(q-2,range(t-2,t+1)),(q,range(t-1,t+2)),(q+2,range(t,t+3))]:
                    for u in tt:
                        yield nn,u
    z={}
    for e in j['literal_regular_blocks']:
        for at in set(out(e)):
            z.setdefault(at,set()).add((e['count'],e['radical_lambda_degree']))
    return [dict(count=v['count'],r=v['r'],dimension=v['odd_domain'],
                required_seed_blocks=sorted(z.get((v['count'],v['r']),[])),
                unsupported=sorted(z.get((v['count'],v['r']),set())-{(5,1),(5,2)}))
            for v in price['output_blocks']]

def load_banks(old):
    out={}
    for r in (1,2):
        d=old['basis_checkpoints'][f'count5_r{r}']
        p=P/d['file']
        assert K.sha(p)==d['sha256']
        data=json.loads(gzip.decompress(p.read_bytes()))
        out[r]=[{(r,u,tuple(m)):F(v) for (r,u,m),v in col} for col in data['columns']]
        assert len(out[r])=={1:17,2:6}[r]
    return out

def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    a=ap.parse_args()
    assert not a.out.exists()
    t=monotonic()
    old=E.hash_check('p05_full32_cartan_85_joint_low_augmentation-20261204.json',BASE)
    j=E.hash_check('p05_full32_cartan_85_joint_parameterization-20261204.json',K.PARAM)
    price=E.hash_check('p05_full32_cartan_85_joint_ad_price-20261204.json',PRICE)
    po=E.hash_check('p05_full32_cartan_85_joint_poles-20261204.json',K.POLE)
    bm=bins(j,price)
    previous={(v['total_count'],v['lambda_radical_degree']) for v in old['completed_blocks']}
    ready=[(q['count'],q['r']) for q in bm if not q['unsupported'] and (q['count'],q['r']) not in previous]
    assert ready and ready[0]==(5,4)
    # This one bounded compiler covers exactly the disjoint r4 block. No
    # second ready block may be skipped before declaring a missing bank.
    assert ready==[(5,4)],ready
    ids=list(map(tuple,old['column_ids']))
    doc=dict(schema='p05-85-disjoint-constant-r4-continuation-v1',
      original_receipt=BASE,parameter_receipt=K.PARAM,ad_price_receipt=PRICE,
      old_rows_preserved=True,column_ids=ids,rows=old['rows'].copy(),
      completed_blocks=old['completed_blocks'].copy(),proved_support_catalog=bm,
      saved_bases={k:v['sha256'] for k,v in old['basis_checkpoints'].items()},
      separate_new_basis_work=0,new_contraction_work=0,
      literal_gate_decided=False,no_r0_basis_retry=True)
    K.commit(a.out,doc)
    mb,mc=S.Meter(),S.Meter()
    try:
        Bk=load_banks(old)
        with TemporaryDirectory(prefix='p05-85-disjoint-') as tmp:
            exe=str(Path(tmp)/'kernel')
            subprocess.run(['c++','-O3','-std=c++17',str(
                Path(__file__).with_name('p05_cartan_sparse_mod_kernel.cpp')),'-o',exe],check=True)
            target_basis,meta=K.global_values(4,5,4,exe,mb)
        assert len(target_basis)==2
        piv=M.Echelon()
        sites=[]
        for k,v in B.matrix(target_basis).items():
            if piv.insert(v,len(sites)) is None:
                sites.append(k)
            if len(sites)==2:
                break
        assert len(sites)==2
        doc['target_basis_meta']=meta
        w,wbind=C.stored_wave()
        p1,p3,hs=J.poles()
        t1=[L.lin(v,p3) for v in po['exact_negative_parameter_kernel']]
        allsrc=[*Bk[1],*Bk[2],*t1,w]
        assert len(allsrc)==26
        f=M.Coefficients()
        cw,nodes,orb=W.orbit(f)
        h=K.actual_h_functionals(f,cw,orb)
        rd=J.Reader(nodes,allsrc)
        norm=[W.normal(v) for v in allsrc]
        spec=compiler(mc)
        for r,u,m in sites:
            assert r==4 and len(m)==15
            d0,d1=spec(u,m,r)
            sr0=pre_d(d0,0)
            sr1=pre_d(d1,0)
            sr2=pre_d(d1,1)
            h0,h1,h2=[[F(0)]*len(allsrc) for _ in range(3)]
            for bank,res in ((sr0,h0),(sr1,h1),(sr2,h2)):
                for (r0,u0,m0),c in bank.items():
                    ww=tuple(x-y for x,y in zip(cl.sum_weight(m0),L.weights[u0]))
                    for i,x in enumerate(rd.ev(h.get((r0-2,ww),{}),u0,m0,r0-2)):
                        res[i]+=c*x
            def eq_read(rows,values,i):
                return sum(c*values[i].get((r,u,C.mask_word(m)),0) for (r,u,m),c in rows.items())
            A={}
            for i in range(23):
                j0=(5,1,i) if i<17 else (5,2,i-17)
                xx=allsrc[i]
                A[j0]=sum(c*xx.get(k,0) for k,c in sr0.items())+eq_read(d1,norm,i)-h1[i]
            for i in range(2):
                k=23+i
                A[('pole',i)]=h0[k]-eq_read(d0,norm,k)+h2[k]
            target=eq_read(d0,norm,25)-h0[25]-h2[25]
            assert len(A)==25
            doc['rows'].append(dict(target_coordinate=(5,r,u,m),nonzero_left=[(j,str(A[j])) for j in ids if A.get(j)],
                         absent_by_proved_degree=[j for j in ids if j not in A],target=str(target),
                         evaluated_left_columns=25))
            panel=[]
            for row in doc['rows']:
                v={tuple(k):x for k,x in row['nonzero_left']}
                panel.append([v.get(j,'0') for j in ids]+[row['target']])
            doc['linear_comparison']=K.kernel_ids(panel,ids)
            doc['separate_new_basis_work']=mb.work
            doc['new_contraction_work']=mc.work+rd.work
            if mb.work+mc.work+rd.work>J.CAP:
                raise S.Bound(('combined cap',mb.work,mc.work,rd.work))
            # Always finish the two rows even if the first exhibits a rank gap.
            K.commit(a.out,doc)
        doc['completed_blocks'].append(dict(total_count=5,lambda_radical_degree=4,independent_rows=2,
                                           target_basis_meta=meta))
        v=doc['linear_comparison']
        if v['rank']<v['augmented_rank']:
            mat={i:{j:F(row[i]) for j,row in enumerate(panel) if F(row[i])} for i in range(len(ids))}
            _,ker=cl.exact_kernel(mat,len(panel))
            y=next(x for x in ker if sum(F(a)*F(v[-1]) for a,v in zip(x,panel)))
            o=[sum(F(a)*F(v[i]) for a,v in zip(y,panel)) for i in range(len(ids)+1)]
            assert all(not x for x in o[:-1]) and o[-1]
            doc.update(literal_gate_decided=True,exact_left_separator=dict(coefficients=y,
                                        target=str(o[-1]),all_125_columns_killed=True))
        else:
            doc.update(stop_at_unsupported_bank=[q for q in bm if (q['count'],q['r']) not in previous|{(5,4)}][0],
                       all_disjoint_saved_bank_blocks_exhausted=True)
    except (S.Bound,C.Stop) as e:
        doc['measured_blocker']=list(e.args)
    doc.update(elapsed=monotonic()-t,peak_rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
               no_prior_rows_replayed=True)
    K.commit(a.out,doc)

if __name__=='__main__':
    main()
