#!/usr/bin/env python3
"""Bounded continuation on the three directions modulo the 53 sealed pivots."""
from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path
import resource
from time import monotonic

import numpy as np

import p05_full32_metric_d9_genuine_chart_batch as B
from p05_full32_metric_d9_momentum_orbit_schur import fold
from p05_full32_metric_d9_schur_continuation import mix, normalize_saved_gauge

A,C,E,J,K,N,P,Q,S=B.A,B.C,B.E,B.J,B.K,B.N,B.P,B.Q,B.S
CH='c799985d954d471ea638059c91bc3097d741eaa76173df27bae2a0c5b8963412'
WORK='f91b43de69fddfc8da221c0a223e3d1f0668656a1047964b02d4a961087ff82c'
NEW=('scalar','22111',0,0,'radical')
ROWS=[52,53,55]
UIP=11281
QR=[0,1,2,3,4,5,6,7,8,9,12]
QT=[10,11,13]


def saved_cols(receipt):
    return {tuple(t['id']):np.array(t['values'],dtype=np.int64)
            for t in receipt['reads'] if 'values' in t}


def lift_projector(ledger,base_gauge):
    gc=base_gauge.copy()
    q=ledger['gauge_shared_read']
    for key,value in zip(q['ids'],normalize_saved_gauge(q),strict=True):
        gc[tuple(key)]=value
    ks=(*B.GAUGES,NEW)
    G=np.array([gc[k] for k in ks],dtype=np.int64).T
    assert J.determinant(G[QR],P)*8949%P==UIP
    L=np.eye(14,dtype=np.int64)[QT]-(G[QT]@Q.T.inverse(G[QR])%P)@np.eye(14,dtype=np.int64)[QR]
    L%=P
    assert not (L@G%P).any()
    assert (L@ledger['after_top_lift']%P).tolist()==[19088,61513,14210]
    return gc,ks,G,L


class Reader:
    def __init__(self,words,cap=15_000_000):
        self.b=B.Batch(words)
        self.words=words
        self.frames={}
        self.cache={}
        self.used=defaultdict(int)
        self.stopped=set()
        self.cap=cap

    def high(self,typ,name):
        k=(typ,name)
        if k not in self.frames:
            self.frames[k]=self.b.highest(typ,name)
        f,le,ri,norm=self.frames[k]
        if typ=='two_form':
            S.weyl=K.P0.bivector_weyl
        else:
            S.weyl=B.weyl
        return f,le,ri,norm

    def data(self,typ,name,mode,F):
        ck=(typ,name,mode)
        if ck not in self.cache:
            ix=(typ,mode)
            if ix not in self.b.packet_cache:
                pp=[]
                if mode=='direct':
                    pp=E.packets(F,self.words)
                else:
                    for sign in (True,False):
                        if mode=='full' or (mode=='active')==sign:
                            pp+=Q.packets(F,sign,words=self.words)
                    eye=np.eye(len(self.words),dtype=np.int64)
                    pp=[q for k,u in enumerate(eye) for q in fold(pp,u,k)]
                assert sum(len(t[3])+len(t[4]) for t in pp)<=2_000_000
                self.b.packet_cache[ix]=pp
            pp=self.b.packet_cache[ix]
            self.cache[ck]=pp,Q.FactoredPlan(F,tuple(map(int,name)),{p[2] for p in pp}),{}
        return self.cache[ck]

    def evaluate(self,key):
        typ,name,idx,*r=key
        if typ=='scalar' and not r:
            mode='direct'
        else:
            mode=r[1] if len(r)>1 else 'direct'
        band=(typ,name,mode)
        if band in self.stopped:
            raise RuntimeError(('prior cap stop for this block',band))
        try:
            f,le,ri,norm=self.high(typ,name)
            li,j=(divmod(idx,len(ri)) if not r else (idx,r[0]))
            pp,pl,cache=self.data(typ,name,mode,f)
            right=ri[j]
            raw=None
            if mode!='direct' and typ=='symmetric_traceless':
                n=norm['copy_normalization']
                T=np.array(n['change_matrix'],dtype=np.int64)
                inv=Q.T.inverse(T)
                right=mix(ri,inv[j])
                raw=dict(orthogonal_to_raw=inv[j].tolist(),original_norm=n['original_highest_copy_gram'][j][j])
            if j not in cache:
                if typ=='scalar':
                    rhs,z=Q.scalar_right(f,pl,right,pp,self.cap-self.used[band])
                elif mode=='direct' and int(name[0])>2:
                    rhs,z=B.factored_read_right(f,pl,right,pp,self.cap-self.used[band],weyl_form=S.weyl)
                else:
                    rhs,z=S.full_right(f,pl,right,pp,self.cap-self.used[band])
                if raw:
                    assert z['norm_inverse']==pow(raw['original_norm'],-1,P)
                self.used[band]+=z['moves']
                cache[j]=rhs,z
                new_right=True
            else:
                new_right=False
            rhs,z=cache[j]
            vals,ec=C.compact_columns(f,pl,le[li],pp,[rhs],len(self.words),self.cap-self.used[band])
            self.used[band]+=ec['moves']
            return np.asarray(vals[0],dtype=np.int64),dict(right_moves=z['moves'] if new_right else 0,
                exterior_moves=ec['moves'],right_peak=z['peak'],left_peak=ec['peak'],raw=raw,
                total_block_moves=self.used[band],packets=len(pp),normalized_pair=[li,j],normalization=norm,
                selected_word_tree_sha256=sha256(json.dumps(pl.path).encode()).hexdigest())
        except RuntimeError:
            self.stopped.add(band)
            raise


def main():
    p=ArgumentParser(description=__doc__)
    for k in ('parent','audit','direct','gauge','out'):
        p.add_argument(k,type=Path)
    p.add_argument('--resume-from',type=Path)
    a=p.parse_args()
    st=monotonic()
    assert N.W.digest(a.parent)==CH and N.W.digest(a.audit)==WORK and not a.out.exists()
    prior,base,saved_d,saved_g=map(A.load,(a.parent,a.audit,a.direct,a.gauge))
    certificate=A.load(Q.DOC/'p05_full32_metric_d9_genuine_53_chart-20261203.json')
    assert N.W.digest(a.direct)==certificate['direct_sha256']
    assert N.W.digest(a.gauge)==certificate['gauge_sha256']
    g,old_gauge,G,L=lift_projector(prior,saved_cols(saved_g))
    d=saved_cols(saved_d)
    ground,ip,U,seal=N.top_system()
    old_top=[ground[i] for i in ip]
    assert list(map(list,old_top))==prior['old_top_ids']
    y=np.asarray(base['residual_after_53'],dtype=np.int64)[[0,1,3]]
    assert y.tolist()==[19088,61513,14210]
    out=dict(schema='p05-56-genuine-53-three-row-quotient-v1',prime=P,parent=CH,prior_audit=WORK,
             word_labels=prior['word_labels'],quotient_rows=ROWS,raw_coordinate_rows=list(range(42,56)),
             old_top_pivots=old_top,old_gauge_pivots=old_gauge,old_gauge_raw_values=G.tolist(),
             quotient_matrix=L.tolist(),target=y.tolist(),old_unit=UIP,attempts=[],pivot_ids=[],
             no_source_or_top_replay=True)
    basis=[]
    reader=Reader(list(map(tuple,prior['word_labels'])))
    saved_old_direct=set(d)
    done=set()
    if a.resume_from:
        old=A.load(a.resume_from)
        assert old['parent']==CH and old['prior_audit']==WORK and old['quotient_matrix']==L.tolist()
        out=old
        out['resumed_from_sha256']=N.W.digest(a.resume_from)
        d.update((tuple(x['id']),np.asarray(x['values'],dtype=np.int64)) for x in out['raw_direct_cache'])
        done={tuple(x['id']) for x in out['attempts']}
        basis=np.asarray(out['pivot_columns'],dtype=np.int64).T.tolist()
        for x in out['attempts']:
            rec=x.get('literal_read')
            if rec:
                k=x['id']
                mode='direct' if len(k)<5 else k[-1]
                band=(*k[:2],mode)
                reader.used[band]=max(reader.used[band],rec['total_block_moves'])
    def save():
        out['seconds']=monotonic()-st
        out['rss_bytes']=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        out['raw_direct_cache']=[dict(id=k,values=v.tolist(),imported=k in saved_old_direct)
                                 for k,v in d.items()]
        t=a.out.with_suffix('.tmp')
        t.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
        t.replace(a.out)
    def add(rec):
        out['attempts'].append(rec)
        if 'projected' not in rec:
            save()
            return False
        z=rec['projected']
        before=len(basis)
        if any(z):
            H=np.array([*basis,z],dtype=np.int64).T
            rank=Q.B.minor(H)['rank']
            if rank>before:
                basis.append(z)
                out['pivot_ids'].append(rec['id'])
        H=np.asarray(basis,dtype=np.int64).reshape(-1,3).T
        rank_aug=Q.B.minor(np.column_stack((H,y)))['rank']
        out.update(rank=len(basis),target_augmented_residue_rank=rank_aug,pivot_columns=H.tolist())
        if len(basis)==3:
            delta=J.determinant(H,P)
            assert delta and rank_aug==3
            w=Q.T.inverse(H)@y%P
            assert np.array_equal(H@w%P,y)
            out.update(three_direction_unit=delta,combined_56_unit=delta*UIP%P,
                       correction_coefficients_mod_prime=w.tolist(),
                       characteristic_zero_common_lift_on_56=True)
        save()
        print(rec['id'],z,'rank',len(basis),'aug',rank_aug,flush=True)
        return len(basis)==3
    for k,v in g.items():
        if k in old_gauge or k in done:
            continue
        if add(dict(id=k,kind='cached gauge',values=v.tolist(),projected=(L@v%P).tolist(),
                    raw_basis='sealed gauge read; unchanged copy',cost=0)):
            return

    # First all cheap low-weight direct columns with at most one old
    # correction and no uncached correction in the opening group.
    jj=[j for j,k in enumerate(ground) if j not in ip]
    cheap={'21111':0,'22100':1,'22200':2,'31100':3,'22111':4,'22210':5,
           '22211':6,'22220':7,'22222':8,'31110':9,'31111':10,'32100':11}
    pool=[j for j in jj if len(np.flatnonzero(U[:,j]))<=1 and
          (int(ground[j][1][0])==2 or ground[j][1] in cheap)]
    pool.sort(key=lambda j:(ground[j][0]!='symmetric_traceless',
                            cheap.get(ground[j][1],15),bool(U[:,j].any()),j))
    def raw_direct(c):
        if c not in d:
            v,proof=reader.evaluate(c)
            d[c]=v
            return v,proof
        return d[c],None

    def direct(j):
        k=ground[j]
        if k in done:
            return False
        rec=dict(id=k,kind='direct nonpivot',archived_top_id=j)
        h=U[:,j]
        ss=[(i,old_top[i],int(h[i])) for i in np.flatnonzero(h)]
        rec['old_top_coefficients_mod_prime']=h.tolist()
        rec['nonzero_top_ids']=[(k,s) for i,k,s in ss]
        try:
            v,z=raw_direct(k)
            rec.update(values=v.tolist(),literal_read=z)
            q=np.zeros(14,dtype=np.int64)
            extra=[]
            for _,k0,s in ss:
                c,p=raw_direct(k0)
                q=(q+s*c)%P
                if p is not None:
                    extra.append(dict(id=k0,values=c.tolist(),read=p))
            z0=(v-q)%P
            rec.update(fresh_old_pivot_reads=extra,top_subtracted_values=z0.tolist(),
                       projected=(L@z0%P).tolist(),characteristic_zero_projection='c - C_T*(T^-1*Top(c))')
        except (AssertionError,RuntimeError,StopIteration,ValueError,KeyError,IndexError) as ex:
            rec['blocker']=repr(ex)
        return add(rec)

    for j in pool[:22]:
        if direct(j):
            return

    # If direct columns do not fill the quotient, retain the raw
    # normalization of the twelve cheapest distinct gauge candidates.
    gauges=[
        ('symmetric_traceless','21111',0,0,'full'),
        ('symmetric_traceless','22100',0,2,'full'),('symmetric_traceless','22100',0,3,'full'),
        ('symmetric_traceless','22200',0,1,'full'),('symmetric_traceless','22200',1,1,'full'),
        ('scalar','22111',0,1,'active'),('scalar','22111',1,1,'active'),
        ('symmetric_traceless','22211',0,0,'full'),('symmetric_traceless','22210',0,0,'full'),
        ('symmetric_traceless','31100',0,0,'full')]
    for k in gauges:
        if k in g or k in done:
            continue
        rec=dict(id=k,kind='new gauge')
        try:
            v,proof=reader.evaluate(k)
            rec.update(values=v.tolist(),literal_read=proof,projected=(L@v%P).tolist())
        except (AssertionError,RuntimeError,StopIteration,ValueError,KeyError,IndexError) as ex:
            rec['blocker']=repr(ex)
        if add(rec):
            return
    for j in pool[22:]:
        if direct(j):
            return
    # Low-boost two-copy corrections and nonextremal one-copy
    # comparisons are still cheap at the fixed coordinate pair.
    tail=[j for j in jj if j not in pool and (
          int(ground[j][1][0])==2 or len(np.flatnonzero(U[:,j]))<=2)]
    tail.sort(key=lambda j:(len(np.flatnonzero(U[:,j])),int(ground[j][1][0]),
                           cheap.get(ground[j][1],15),j))
    for j in tail[:28]:
        if direct(j):
            return
    out['bounded_screen_exhausted']=True
    save()


if __name__=='__main__':
    main()
