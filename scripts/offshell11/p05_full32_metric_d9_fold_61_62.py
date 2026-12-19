#!/usr/bin/env python3
"""Fold the two residual coordinates of the noncontiguous 62-row carry."""
from argparse import ArgumentParser
from collections import defaultdict
from pathlib import Path
from time import monotonic
import gzip
import json
import resource

import numpy as np

import p05_full32_metric_d9_quotient_56 as R
from p05_full32_metric_d9_momentum_orbit_schur import fold
from p05_full32_metric_d9_schur_continuation import mix

A,B,C,E,J,N,P,Q,S=R.A,R.B,R.C,R.E,R.J,R.N,R.P,R.Q,R.S
SEAL='5ec0a3bc5ffce68ad5fb8095836240e233ca184d6119fc033320a24427923ee6'
PANEL='4d698b701307164f8d468db99194f8f189f51bd3e0c1d3568ef269c01fe25d38'
TARGET='b8082b5afe81725d839f4de8a4841756ebf24d915d6f83d658546c4481538094'
Y=np.array([38327,34410],dtype=np.int64)
PROW=[61,62]


class BiReader:
    def __init__(self,words,W,raw):
        self.r=R.Reader(words)
        self.words=words
        self.W=W
        self.raw=raw
        self.pack={}
        self.plans={}
        self.used=defaultdict(int)
        self.blocked=set()

    def eval(self,key):
        typ,h,i,*rest=key
        mode=rest[-1] if len(rest)==2 else 'direct'
        band=(typ,h,mode)
        if band in self.blocked:
            raise RuntimeError(('cap already reached on band',band))
        f,le,ri,norm=self.r.high(typ,h)
        i,j=(i,rest[0]) if rest else divmod(i,len(ri))
        a=typ,mode
        if a not in self.pack:
            if mode=='direct':
                old=E.packets(f,self.words)
            else:
                old=[]
                for sign in (True,False):
                    if mode=='full' or (mode=='active')==sign:
                        old+=Q.packets(f,sign,words=self.words)
            new=[pp for k,t in enumerate(self.W) for pp in fold(old,t,k)]
            assert sum(len(p[3])+len(p[4]) for p in new)<=2_000_000
            self.pack[a]=(new,len(old))
        pp,raw_count=self.pack[a]
        if band not in self.plans:
            self.plans[band]=(Q.FactoredPlan(f,tuple(map(int,h)),{r[2] for r in pp}),{})
        plan,ca=self.plans[band]
        basis=ri[j]
        decomp=None
        transform=None
        if mode!='direct' and typ=='symmetric_traceless':
            n=norm['copy_normalization']
            T=np.asarray(n['change_matrix'],dtype=np.int64)
            ns=np.diag(np.asarray(n['original_highest_copy_gram'],dtype=np.int64))
            rawj=(*key[:3],j,mode)
            old=[]
            for k in range(j):
                k0=(*rawj[:3],k,mode)
                a0=self.raw(k0)
                if a0 is None:
                    break
                old.append(a0)
            if j and len(old)==j:
                A0=np.asarray(old,dtype=np.int64)
                lift=(T[j,:j]@(ns[:j,None]*A0%P))%P
                transform=(n['unit_pivots'][j],int(ns[j]),lift)
                decomp=dict(copy='raw via cached orthogonal compensation',
                            raw_norm=int(ns[j]),orthogonal_norm=n['unit_pivots'][j],
                            orthogonal_from_raw=T[j].tolist(),lower_raw=old)
            else:
                z=Q.T.inverse(T)[j]
                basis=mix(ri,z)
                decomp=dict(copy='raw',raw_norm=int(ns[j]),raw_from_orthogonal=z.tolist())
        elif mode!='direct' and typ=='two_form':
            decomp=dict(copy='orthogonal',orthogonal_norm=norm['copy_normalization']['unit_norms'][j])
        slot=(j,'ortho' if transform else 'raw_or_direct')
        try:
            read_cost=0
            if slot not in ca:
                if typ=='scalar':
                    rhs,r=Q.scalar_right(f,plan,basis,pp,Q.CAP-self.used[band])
                elif mode=='direct' and int(h[0])>2:
                    rhs,r=B.factored_read_right(f,plan,basis,pp,Q.CAP-self.used[band],weyl_form=S.weyl)
                else:
                    rhs,r=S.full_right(f,plan,basis,pp,Q.CAP-self.used[band])
                read_cost=r['moves']
                self.used[band]+=read_cost
                if decomp:
                    ns=decomp.get('orthogonal_norm',decomp.get('raw_norm'))
                    assert r['norm_inverse']==pow(ns,-1,P)
                ca[slot]=rhs,r
            rhs,r=ca[slot]
            # One shared left descent reads both already-folded rows.
            ans,z=C.compact_columns(f,plan,le[i],pp,[rhs],len(self.W),Q.CAP-self.used[band])
            self.used[band]+=z['moves']
        except RuntimeError:
            self.blocked.add(band)
            raise
        val=np.array(ans[0],dtype=np.int64)
        if transform:
            g,n,v=transform
            decomp['orthogonal_values']=val.tolist()
            val=(g*val-v)*pow(n,-1,P)%P
        return val.tolist(),dict(raw_packets=raw_count,folded_packets=len(pp),right_copy=decomp,
                highest_normalization=norm,normalized_pair=[i,j],right_moves=read_cost,
                left=z,combined_band_moves=self.used[band],folded_before_exterior=True)


def main():
    p=ArgumentParser(description=__doc__)
    for k in ('carry','panel','target','out'):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    assert all(N.W.digest(f)==s for f,s in ((a.carry,SEAL),(a.panel,PANEL),(a.target,TARGET)))
    assert not a.out.exists()
    st=monotonic()
    carry,pa,ta=map(A.load,(a.carry,a.panel,a.target))
    c=carry['panels'][-1]
    raw={tuple(k):v for k,v in pa['raw_cache']}
    ids,ix,Tc,ts=N.top_system()
    idx={k:i for i,k in enumerate(ids)}
    tops=[ids[j] for j in ix]
    tau=lambda k:Tc[:,idx[k]] if len(k)<5 else np.zeros(42,dtype=np.int64)
    U=np.asarray(pa['old_row_elimination'],dtype=np.int64)
    W=np.column_stack((-U[[1,2]],np.eye(4,dtype=np.int64)[[1,2]]))%P
    row_idx=np.flatnonzero(np.any(W,axis=0))
    assert W.shape==(2,22)
    assert c['subset_row_ids']==[*range(61),63] and c['subset_unit']==36376
    assert np.array_equal(Y,c['residual_after_subset_lift'][1:3])
    assert int(Y[1]-21052*Y[0])%P==0
    piv=set(map(tuple,c['subset_kernel_pivots']))
    def cached_raw(key):
        x=raw.get(key)
        if x is not None and all(x[j] is not None for j in row_idx):
            return (W[:,row_idx]@np.array([x[j] for j in row_idx],dtype=np.int64)%P).tolist()
        return None
    saved=set()
    # Reuse every successful full-panel contraction. Verify the reduction
    # agrees before selecting any fresh column.
    for z in pa['attempts']:
        if 'projected' not in z:continue
        k=tuple(z['id'])
        v=np.asarray(cached_raw(k),dtype=np.int64)
        h=tau(k)
        for j in np.flatnonzero(h):
            v=(v-int(h[j])*np.asarray(cached_raw(tops[j]),dtype=np.int64))%P
        assert v.tolist()==z['projected'][1:3]
        saved.add(k)
    assert all(not any(v['projected'][1:3]) for v in pa['attempts'] if v.get('gains_minor'))
    assert c['residual'][1:3]==Y.tolist()
    cf=Q.DOC/'p05_full32_metric_d9_compact_full_chart-20261203-ledger.json.gz'
    assert N.W.digest(cf)==B.CHART
    ch=json.loads(gzip.decompress(cf.read_bytes()))
    words=[tuple(r['word']) for r in ch['coordinate_rows'][42:64]]
    op=BiReader(words,W,cached_raw)
    out=dict(schema='p05-d9-folded-61-62-against-62-v1',parent=SEAL,parent_panel=PANEL,
             target_sha256=TARGET,archived_top_sha256=ts,prime=P,word_labels=words,
             literal_rows=list(range(42,64)),literal_functionals=W.tolist(),projected_rows=PROW,
             kept_rows=c['subset_row_ids'],old_unit=36376,target=Y.tolist(),
             transverse_coordinate='q62 - 21052*q61 at the good prime',
             cached_check_count=len(saved),attempts=[],pivots=[],tests_replayed=False)
    buf={}
    hcols=[]
    def write():
        out.update(seconds=monotonic()-st,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        t=a.out.with_suffix('.tmp')
        t.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
        t.replace(a.out)
    write()
    def F(k):
        if k not in buf:
            a0=cached_raw(k)
            buf[k]=(a0,None) if a0 is not None else op.eval(k)
        return buf[k]
    todo=[]
    cheap=['22111','21111','22000']
    for j,k in enumerate(ids):
        if j in ix or k in saved or k in piv or k[1] not in cheap:continue
        if all(cached_raw(tops[i]) is not None for i in np.flatnonzero(Tc[:,j])):
            todo.append(k)
    todo.sort(key=lambda k:(cheap.index(k[1]),k[0]!='symmetric_traceless',k))
    todo+=[
        ('symmetric_traceless','31100',0,3,'full'),
        ('symmetric_traceless','31110',1,0,'full'),('symmetric_traceless','31110',0,1,'full'),
        ('symmetric_traceless','31110',1,1,'full'),('symmetric_traceless','31110',0,2,'full'),
        ('two_form','31100',0,1,'full'),('two_form','31100',0,2,'full'),
        ('symmetric_traceless','31111',0,0,'full'),('symmetric_traceless','31111',0,1,'full'),
        ('symmetric_traceless','32100',0,0,'full'),('symmetric_traceless','32100',0,1,'full'),
        ('symmetric_traceless','32100',0,2,'full'),('two_form','31110',0,0,'full'),
        ('two_form','31110',1,0,'full'),('two_form','32100',0,0,'full'),
        ('scalar','22111',0,1,'radical'),('scalar','22111',1,1,'radical'),
        ('symmetric_traceless','22100',0,3,'full'),('symmetric_traceless','22111',0,4,'full')]
    todo.extend(k for j,k in enumerate(ids) if k[0]=='two_form' and k[1] in ('31100','31110','31111','32100')
                and j not in ix and np.count_nonzero(Tc[:,j])<=1)
    checked=set()
    for k in todo:
        if k in saved or k in checked or k in piv:continue
        checked.add(k)
        rec=dict(id=k)
        try:
            rawv,proof=F(k)
            h=tau(k)
            z=np.asarray(rawv,dtype=np.int64)
            support=[]
            for i in np.flatnonzero(h):
                tv,read=F(tops[i])
                coeff=int(h[i])
                support.append(dict(id=tops[i],coefficient=coeff,values=tv,read=read))
                z=(z-coeff*np.asarray(tv,dtype=np.int64))%P
            transverse=int(z[1]-21052*z[0])%P
            rec.update(raw_functionals=rawv,literal_read=proof,top_support=support,
                       projected=z.tolist(),transverse=transverse)
            H=np.array([*hcols,z.tolist()],dtype=np.int64).T
            if Q.B.minor(H)['rank']>len(hcols):
                hcols.append(z.tolist())
                out['pivots'].append(k)
            H=np.array(hcols,dtype=np.int64).reshape(-1,2).T
            ar=Q.B.minor(np.column_stack((H,Y)))['rank']
            out.update(pivot_columns=H.tolist(),tested_quotient_rank=len(hcols),target_augmented_rank=ar)
            if len(hcols)==2:
                v=J.determinant(H,P)
                w=Q.T.inverse(H)@Y%P
                assert np.array_equal(H@w%P,Y)
                out.update(quotient_unit=v,combined_unit=36376*v%P,
                           common_lift_64_by_unit=True,correction_weights_mod_prime=w.tolist())
        except (ValueError,AssertionError,RuntimeError,StopIteration,IndexError,KeyError) as ex:
            rec['blocker']=repr(ex)
        out['attempts'].append(rec)
        write()
        print(k,rec.get('projected'),rec.get('transverse'),rec.get('blocker'),'rank',len(hcols),flush=True)
        if len(hcols)==2:
            return
    out.update(common_lift_64_by_unit=False,bounded_screen_exhausted=True,
               no_rank_one_rational_promotion=True,no_full_image_exclusion=True)
    write()


if __name__=='__main__':
    main()
