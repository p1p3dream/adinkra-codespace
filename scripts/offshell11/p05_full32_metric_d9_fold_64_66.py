#!/usr/bin/env python3
"""Test only the two open Schur rows of the 66-row genuine carry."""
from argparse import ArgumentParser
from collections import defaultdict
from pathlib import Path
from time import monotonic
import gzip
import json
import resource

import numpy as np

import p05_full32_metric_d9_quotient_56 as R
from p05_full32_metric_d9_quotient_56 import A,B,E,J,N,P,Q,S
from p05_full32_metric_d9_schur_continuation import mix
from p05_full32_metric_d9_momentum_orbit_schur import fold
from p05_full32_metric_d9_momentum_transpose_d2 import left_transpose

SEAL='14b6ee99ab30a6e2f36d9aaadac60a411bbd6176072c11d3d5f32c18a848605c'
FOLDED='b610796bc60c97d04668fa4c3f92ac36d60e614a22d2aab831e1543e4c2422f9'
LITERAL='99b98af5979e243ba9e48e988476862b284a4d9a412f59c601b5ac79e6fca8bd'
TARGET='b8082b5afe81725d839f4de8a4841756ebf24d915d6f83d658546c4481538094'
Y=np.array([40597,33455],dtype=np.int64)
ROWS=(64,66)
SLOPE=63782


class Dual:
    def __init__(self,words,W,cache,*,check_left=True):
        self.words,self.W=words,W
        self.reader=R.Reader(words)
        self.cache=cache
        self.check_left=check_left
        self.pp,self.plans,self.rr={}, {}, {}
        self.used=defaultdict(int)
        self.stopped=set()

    def packet_data(self,kind,mode,f):
        pa=(kind,mode)
        if pa not in self.pp:
            if mode=='direct':
                full=E.packets(f,self.words)
            else:
                full=[]
                for a in (True,False):
                    if mode=='full' or (mode=='active')==a:
                        full+=Q.packets(f,a,words=self.words)
            pack=[p for q,w in enumerate(self.W) for p in fold(full,w,q)]
            assert sum(len(t[3])+len(t[4]) for t in pack)<=2_000_000
            self.pp[pa]=(pack,len(full))
        return self.pp[pa]

    def evaluate(self,key):
        kind,lab,i,*ext=key
        mode=ext[-1] if len(ext)==2 else 'direct'
        band=(kind,lab,mode)
        if band in self.stopped:
            raise RuntimeError(('prior cap stop',band))
        f,le,ri,n=self.reader.high(kind,lab)
        i,j=(i,ext[0]) if ext else divmod(i,len(ri))
        assert i<len(le) and j<len(ri)
        pp,old_packets=self.packet_data(kind,mode,f)
        if band not in self.plans:
            self.plans[band]=Q.FactoredPlan(f,tuple(map(int,lab)),{p[2] for p in pp})
        pl=self.plans[band]
        def same_left(l):return (kind,lab,l,j,mode) if mode!='direct' else None
        requested=[i]
        known=None
        if mode!='direct' and self.check_left:
            for ell in range(len(le)):
                if ell==i:continue
                v=self.cache(same_left(ell))
                if v is not None:
                    requested.append(ell)
                    known=v
                    break
        basis=ri[j]
        restore=None
        transforms=None
        norm=None
        if mode!='direct' and kind=='symmetric_traceless':
            c=n['copy_normalization']
            T=np.asarray(c['change_matrix'],dtype=np.int64)
            rd=np.diag(np.asarray(c['original_highest_copy_gram'],dtype=np.int64))
            old=[]
            for ell in requested:
                row=[self.cache((kind,lab,ell,k,mode)) for k in range(j)]
                old.append(row)
            if j and all(v is not None for row in old for v in row):
                norm=c['unit_pivots'][j]
                transforms=[(T[j,:j]@(rd[:j,None]*np.asarray(vals,dtype=np.int64)%P))%P for vals in old]
                restore=dict(basis='orthogonal with raw compensation',raw_norm=int(rd[j]),
                             orthogonal_norm=norm,orthogonal_from_raw=T[j].tolist(),
                             lower_raw_values=old)
            else:
                u=Q.T.inverse(T)[j]
                basis=mix(ri,u)
                norm=int(rd[j])
                restore=dict(basis='raw',raw_norm=norm,raw_from_orthogonal=u.tolist())
        elif mode!='direct' and kind=='two_form':
            norm=n['copy_normalization']['unit_norms'][j]
            restore=dict(basis='orthogonal',norm=norm)
        addr=(*band,j,transforms is not None)
        read_cost=0
        try:
            if addr not in self.rr:
                if kind=='scalar':
                    rhs,z=Q.scalar_right(f,pl,basis,pp,Q.CAP-self.used[band])
                elif mode=='direct' and int(lab[0])>2:
                    rhs,z=B.factored_read_right(f,pl,basis,pp,Q.CAP-self.used[band],weyl_form=S.weyl)
                else:
                    rhs,z=S.full_right(f,pl,basis,pp,Q.CAP-self.used[band])
                read_cost=z['moves']
                self.used[band]+=read_cost
                self.rr[addr]=rhs,z
            rhs,z=self.rr[addr]
            if norm is not None:assert z['norm_inverse']==pow(int(norm),-1,P)
            values=[]
            adj=[]
            for q in range(len(self.W)):
                sub={k:{a:v for a,v in d.items() if pp[a][0]==q} for k,d in rhs.items()}
                sub={k:v for k,v in sub.items() if v}
                v,st=left_transpose(f,pl,[le[l] for l in requested],pp,sub,Q.CAP-self.used[band])
                self.used[band]+=st['moves']
                values.append(v)
                adj.append(st)
        except RuntimeError:
            self.stopped.add(band)
            raise
        V=np.asarray(values,dtype=np.int64).T
        if transforms is not None:
            restore['orthogonal_values']=V.tolist()
            V=(int(norm)*V-np.asarray(transforms,dtype=np.int64))*pow(restore['raw_norm'],-1,P)%P
        if known is not None:
            assert V[1].tolist()==known
        return V[0].tolist(),dict(normalization=n,right_norm_inverse=z.get('norm_inverse'),
                                  restored=restore,raw_packets=old_packets,folded_packets=len(pp),
                                  normalized_pair=[i,j],control_left=requested[1:],
                                  cached_control=known,control_agreed=known is not None,
                                  right_moves=read_cost,dual=adj,combined_band_moves=self.used[band])


def main():
    a=ArgumentParser(description=__doc__)
    for k in ('audit66','fold66','literal66','target','out'):
        a.add_argument(k,type=Path)
    x=a.parse_args()
    st=monotonic()
    assert all(N.W.digest(k)==h for k,h in ((x.audit66,SEAL),(x.fold66,FOLDED),(x.literal66,LITERAL),(x.target,TARGET)))
    assert not x.out.exists()
    o,fo,l,t=map(A.load,(x.audit66,x.fold66,x.literal66,x.target))
    assert o['selected_rank_lower']==66 and o['common_unit']==48503
    assert o['certified_row_ids']==[*range(64),65,67]
    assert o['correction_weights_mod_prime']==[8209,22411]
    assert o['residual_after_selected_lift'][::2]==Y.tolist()
    assert (Y[1]-SLOPE*Y[0])%P==0
    W=np.asarray(fo['literal_functionals'],dtype=np.int64)[[0,2]]
    W0=np.column_stack((-np.asarray(l['old_row_elimination'],dtype=np.int64),np.eye(4,dtype=np.int64)))%P
    assert np.array_equal(W0[[0,2]],W)
    assert np.array_equal(np.asarray([r['read'] for r in o['candidates']],dtype=np.int64)[:,[0,2]],np.zeros((2,2),dtype=np.int64))
    use=np.flatnonzero(np.any(W,axis=0))
    rv={tuple(k):v for k,v in l['raw_cache']}
    ids,ip,T,_=N.top_system()
    top=[ids[j] for j in ip]
    where={k:i for i,k in enumerate(ids)}
    tau=lambda k:T[:,where[k]] if len(k)<5 else np.zeros(42,dtype=np.int64)
    imported={}
    def L(k):
        if k in imported:return imported[k]
        v=rv.get(k)
        if v is not None and all(v[i] is not None for i in use):
            return (W[:,use]@np.asarray([v[i] for i in use],dtype=np.int64)%P).tolist()
        return None
    old_good=set()
    for c in l['attempts']:
        if 'projected' not in c:continue
        k=tuple(c['id'])
        v=np.asarray(L(k),dtype=np.int64)
        for j in np.flatnonzero(tau(k)):
            v=(v-int(tau(k)[j])*np.asarray(L(top[j]),dtype=np.int64))%P
        assert v.tolist()==c['projected'][::2]
        old_good.add(k)
    for r in fo['attempts']:
        if 'projected' in r:
            k=tuple(r['id'])
            imported[k]=r['projected'][::2]
            old_good.add(k)
    chart=Q.DOC/'p05_full32_metric_d9_compact_full_chart-20261203-ledger.json.gz'
    assert N.W.digest(chart)==B.CHART
    co=json.loads(gzip.decompress(chart.read_bytes()))['coordinate_rows']
    assert all(t['targets'][42+j]['coordinate']==co[42+j] for j in range(26))
    words=[tuple(co[42+j]['word']) for j in use]
    reader=Dual(words,W[:,use],L)
    out=dict(schema='p05-folded-64-66-after-66-v1',parent=SEAL,folded66=FOLDED,literal66=LITERAL,
             target_sha256=TARGET,rows=ROWS,residual=Y.tolist(),old_unit=48503,
             literal_functionals=W.tolist(),used_literals=(use+42).tolist(),
             two_previous_gains_zero=True,old_candidates_verified=len(old_good),attempts=[],
             pivot_ids=[],transverse=f'q66 - {SLOPE}*q64',no_source_or_top_replay=True)
    def save():
        out.update(seconds=monotonic()-st,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        u=x.out.with_suffix('.tmp')
        u.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
        u.replace(x.out)
    memo={}
    def read(k):
        if k not in memo:
            val=L(k)
            memo[k]=(val,None) if val is not None else reader.evaluate(k)
        return memo[k]
    todo=[
        ('symmetric_traceless','31110',1,1,'full'),
        ('symmetric_traceless','31110',0,2,'full'),('symmetric_traceless','31110',1,2,'full'),
        ('symmetric_traceless','31111',0,0,'full'),('symmetric_traceless','31111',0,1,'full'),
        ('two_form','31110',1,0,'full'),('two_form','31100',0,2,'full'),
        ('symmetric_traceless','32100',0,0,'full'),('symmetric_traceless','32100',0,1,'full'),
        ('symmetric_traceless','22111',0,4,'full'),('symmetric_traceless','22111',1,4,'full')]
    for j,k in enumerate(ids):
        if j in ip or k in old_good:continue
        t0=np.flatnonzero(T[:,j])
        if k[1] in ('22111','21111') and all(L(top[i]) is not None for i in t0):
            todo.append(k)
    todo.extend(k for j,k in enumerate(ids) if j not in ip and k[0]=='two_form'
                and k[1] in ('31110','31111','32100') and np.count_nonzero(T[:,j])<=1)
    H=[]
    seen=set()
    save()
    for k in todo:
        if k in old_good or k in seen:continue
        seen.add(k)
        rec=dict(id=k)
        try:
            v,r=read(k)
            raw=np.asarray(v,dtype=np.int64)
            support=[]
            for j in np.flatnonzero(tau(k)):
                val,p0=read(top[j])
                s=int(tau(k)[j])
                support.append(dict(id=top[j],coefficient=s,folded=val,proof=p0))
                raw=(raw-s*np.asarray(val,dtype=np.int64))%P
            if len(k)==5:
                # The source has identically zero top.  This remains a raw
                # folded value and can compensate higher copies.
                imported[k]=v
            rec.update(raw_folded=v,proof=r,top_support=support,projected=raw.tolist(),
                       transverse=int(raw[1]-SLOPE*raw[0])%P)
            F=np.array([*H,raw.tolist()],dtype=np.int64).T
            if Q.B.minor(F)['rank']>len(H):
                H.append(raw.tolist())
                out['pivot_ids'].append(k)
        except (AssertionError,RuntimeError,StopIteration,ValueError,IndexError,KeyError) as exc:
            rec['blocker']=repr(exc)
        out['attempts'].append(rec)
        M=np.asarray(H,dtype=np.int64).reshape(-1,2).T
        rank=Q.B.minor(np.column_stack((M,Y)))['rank']
        out.update(quotient_rank=len(H),target_augmented_rank=rank,pivot_columns=M.tolist())
        if len(H)==2:
            u=J.determinant(M,P)
            b=Q.T.inverse(M)@Y%P
            assert np.array_equal(M@b%P,Y)
            out.update(common_68_by_unit=True,joint_unit=u*48503%P,quotient_unit=u,
                       correction_coefficients_mod_prime=b.tolist())
        save()
        print(k,rec.get('projected'),rec.get('blocker'),'rank',len(H),'aug',rank,flush=True)
        if len(H)==2:return
    out.update(common_68_by_unit=False,bounded_screen_exhausted=True)
    save()


if __name__=='__main__':
    main()
