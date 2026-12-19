#!/usr/bin/env python3
"""Probe one fixed residual covector before exterior descent."""
from argparse import ArgumentParser
from collections import defaultdict
from pathlib import Path
import gzip
import json
import resource
from time import monotonic

import numpy as np

import p05_full32_metric_d9_quotient_56 as R
from p05_full32_metric_d9_momentum_orbit_schur import fold
from p05_full32_metric_d9_momentum_transpose_d2 import left_transpose
from p05_full32_metric_d9_schur_continuation import mix

A,B,C,E,J,N,P,Q,S=R.A,R.B,R.C,R.E,R.J,R.N,R.P,R.Q,R.S
SEAL='6e53f3dd1556583ea0d534ae2739dc1cd6eb3e7c674a65f7d5e65d917f636c22'
PANEL='073cab928717bb02f07bb030d3f8e35c7aebde4570a98adb08a38185b37da830'
TARGET='b8082b5afe81725d839f4de8a4841756ebf24d915d6f83d658546c4481538094'
D=(-50346,-18862,-35175,1)


class FoldedReader:
    def __init__(self,words,W):
        self.words=words
        self.W=W
        self.read=R.Reader(words)
        self.pack={}
        self.by={}
        self.use=defaultdict(int)
        self.blocked=set()

    def eval(self,key):
        typ,lab,li,*rest=key
        mode=rest[-1] if len(rest)==2 else 'direct'
        band=(typ,lab,mode)
        if band in self.blocked:
            raise RuntimeError(('block already reached the cap',band))
        f,le,ri,norm=self.read.high(typ,lab)
        li,j=(li,rest[0]) if rest else divmod(li,len(ri))
        k=(typ,mode)
        if k not in self.pack:
            if mode=='direct':
                base=E.packets(f,self.words)
            else:
                base=[]
                for b in (True,False):
                    if mode=='full' or (mode=='active')==b:
                        base+=Q.packets(f,b,words=self.words)
            pp=fold(base,self.W,0)
            assert sum(len(t[3])+len(t[4]) for t in pp)<=2_000_000
            self.pack[k]=pp,len(base)
        pp,nb=self.pack[k]
        if band not in self.by:
            self.by[band]=Q.FactoredPlan(f,tuple(map(int,lab)),{t[2] for t in pp}),{}
        plan,cache=self.by[band]
        basis=ri[j]
        normalization=None
        if mode!='direct' and typ=='symmetric_traceless':
            meta=norm['copy_normalization']
            A0=Q.T.inverse(np.asarray(meta['change_matrix'],dtype=np.int64))
            basis=mix(ri,A0[j])
            normalization=dict(kind='raw',orthogonal_to_raw=A0[j].tolist(),
                               norm=meta['original_highest_copy_gram'][j][j])
        if mode!='direct' and typ=='two_form':
            normalization=dict(kind='orthogonal',norm=norm['copy_normalization']['unit_norms'][j])
        try:
            new=j not in cache
            if new:
                if typ=='scalar':
                    rhs,rr=Q.scalar_right(f,plan,basis,pp,Q.CAP-self.use[band])
                elif mode=='direct' and int(lab[0])>2:
                    rhs,rr=B.factored_read_right(f,plan,basis,pp,Q.CAP-self.use[band],weyl_form=S.weyl)
                else:
                    rhs,rr=S.full_right(f,plan,basis,pp,Q.CAP-self.use[band])
                self.use[band]+=rr['moves']
                if normalization:
                    assert rr['norm_inverse']==pow(normalization['norm'],-1,P)
                cache[j]=rhs,rr
            rhs,rr=cache[j]
            ans,ll=left_transpose(f,plan,[le[li]],pp,rhs,Q.CAP-self.use[band])
            self.use[band]+=ll['moves']
        except RuntimeError:
            self.blocked.add(band)
            raise
        return ans[0],dict(raw_packets=nb,folded_packets=len(pp),normalized_pair=[li,j],
                          folded_before_exterior=True,highest_norm_data=norm,right_copy=normalization,
                          count_right_moves=rr['moves'] if new else 0,left=ll,
                          combined_block_moves=self.use[band])


def main():
    ap=ArgumentParser(description=__doc__)
    for k in ('carry','panel','target','out'):
        ap.add_argument(k,type=Path)
    u=ap.parse_args()
    assert N.W.digest(u.carry)==SEAL and N.W.digest(u.panel)==PANEL and N.W.digest(u.target)==TARGET
    assert not u.out.exists()
    st=monotonic()
    audit,pan,src=map(A.load,(u.carry,u.panel,u.target))
    ca=audit['panels'][-1]['compatible_prefix_carry']
    y=np.array([t['raw_source_mod_prime'] for t in src['targets']],dtype=np.int64)
    H=np.asarray([z['projected'] for z in pan['attempts'] if z.get('gains_minor')],dtype=np.int64).T
    l=np.array(D,dtype=np.int64)
    assert not (l@H%P).any() and int(l@pan['residual_after_old_witness']%P)==42783
    assert int(ca['unit'])*42783%P==61172
    W=np.r_[(-l@np.array(pan['old_row_elimination'],dtype=np.int64))%P,l%P]
    assert W[-1]==1 and len(W)==18
    ids,ij,U,_=N.top_system()
    top=[ids[i] for i in ij]
    index={k:i for i,k in enumerate(ids)}
    tau=lambda k: U[:,index[k]] if len(k)<5 else np.zeros(42,dtype=np.int64)
    raw={tuple(k):v for k,v in ca['raw_cache']}
    piv=tuple(map(tuple,ca['kernel_pivots']))
    G=np.asarray(ca['corrected_kernel_square'],dtype=np.int64)
    b,c=map(lambda k:np.asarray(ca[k],dtype=np.int64),('btop','kernel_coefficients'))
    assert J.determinant(G,P)*8949%P==39152
    corrected_end=[]
    for k in piv:
        z=int(raw[k][-1])
        for i in np.flatnonzero(tau(k)):
            z-=int(tau(k)[i])*int(raw[top[i]][-1])
        corrected_end.append(z%P)
    assert not (W@np.vstack((G,corrected_end))%P).any()
    path=Q.DOC/'p05_full32_metric_d9_compact_full_chart-20261203-ledger.json.gz'
    assert N.W.digest(path)==B.CHART
    chart=json.loads(gzip.decompress(path.read_bytes()))
    words=[tuple(z['word']) for z in chart['coordinate_rows'][42:60]]
    fr=FoldedReader(words,W)
    out=dict(schema='p05-d9-row59-folded-functional-v1',parent=SEAL,panel=PANEL,target_sha256=TARGET,
             chart_sha256=B.CHART,rows=list(range(42,60)),word_labels=words,prime=P,
             four_row_functional=D,literal_functional=W.tolist(),residual=42783,
             pivot_59_unit=39152,attempts=[],top_functional_reads=[],cached_sanity=0)
    fcache={}
    def save():
        out.update(seconds=monotonic()-st,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        t=u.out.with_suffix('.tmp')
        t.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
        t.replace(u.out)
    def F(key):
        if key not in fcache:
            v=raw.get(key)
            if v is not None and len(v)==18 and not any(v[j] is None for j in np.flatnonzero(W)):
                fcache[key]=int(W@np.array([0 if x is None else x for x in v],dtype=np.int64)%P),None
            else:
                fcache[key]=fr.eval(key)
        return fcache[key]
    completed={tuple(x['id']) for x in pan['attempts'] if 'projected' in x}
    for r in pan['attempts']:
        if 'projected' not in r:continue
        k=tuple(r['id'])
        a,_=F(k)
        t=0
        for j in np.flatnonzero(tau(k)):
            z,_=F(top[j])
            t+=int(tau(k)[j])*z
        assert int(l@r['projected']%P)==(a-t)%P
        out['cached_sanity']+=1
    save()
    # Cheap direct candidates with a fully imported top correction first.
    selected=[]
    qs=['22111','21111','22000']
    for j,k in enumerate(ids):
        if j in ij or k in completed or k in piv or k[1] not in qs:
            continue
        if all(top[i] in fcache or (
               top[i] in raw and all(raw[top[i]][t] is not None for t in np.flatnonzero(W)))
               for i in np.flatnonzero(U[:,j])):
            selected.append(k)
    selected.sort(key=lambda k:(qs.index(k[1]),k[0]!='symmetric_traceless',k))
    selected += [
        ('symmetric_traceless','31100',0,2,'full'),('symmetric_traceless','31100',0,3,'full'),
        ('symmetric_traceless','31110',1,0,'full'),('symmetric_traceless','31110',0,1,'full'),
        ('symmetric_traceless','31110',1,1,'full'),('symmetric_traceless','31110',0,2,'full'),
        ('two_form','31100',0,1,'full'),('two_form','31100',0,2,'full'),
        ('symmetric_traceless','31111',0,0,'full'),('symmetric_traceless','31111',0,1,'full'),
        ('symmetric_traceless','32100',0,0,'full'),('symmetric_traceless','32100',0,1,'full'),
        ('symmetric_traceless','21111',0,1,'full'),('symmetric_traceless','21111',0,2,'full'),
        ('symmetric_traceless','22200',1,1,'full'),('symmetric_traceless','22111',0,4,'full')]
    win=None
    errors=(ValueError,AssertionError,RuntimeError,StopIteration,IndexError,KeyError)
    for key in selected:
        if key in completed or key in piv:
            continue
        rec=dict(id=key)
        try:
            v,r=F(key)
            tw=tau(key)
            z=0
            support=[]
            for j in np.flatnonzero(tw):
                f,p=F(top[j])
                a=int(tw[j])
                z=(z+a*f)%P
                support.append(dict(id=top[j],coefficient=a,value=f,read=p))
            a=(v-z)%P
            rec.update(folded_value=v,read=r,top_support=support,top_subtraction=z,final_L=a)
            if a:
                win=key
                out.update(winner=key,winner_final_L=a,combined_unit=39152*a%P,
                           common_lift_60_by_unit=True)
        except errors as ex:
            rec['blocker']=repr(ex)
        out['attempts'].append(rec)
        save()
        print(key,rec.get('final_L'),rec.get('blocker'),flush=True)
        if win:
            break
    if win is None:
        out.update(common_lift_60_by_unit=False,scoped_blocker='bounded functional candidates exhausted')
        save()
        return
    # Only the winner needs literal prefix reads to carry its weights.
    def literal(k):
        v=raw.get(k)
        if v is None:
            v=[None]*18
            raw[k]=v
        missing=[j for j,x in enumerate(v) if x is None and j<17]
        if missing:
            # The folded certificate already supplies the 18th read.
            rr=R.Reader([words[j] for j in missing])
            z,p=rr.evaluate(k)
            for j,n in zip(missing,z.tolist(),strict=True):
                v[j]=n
            out.setdefault('winner_unfolded_read',[]).append(dict(id=k,rows=[42+j for j in missing],values=z.tolist(),proof=p))
            save()
        exact_fold,_=F(k)
        if v[-1] is None:
            v[-1]=(exact_fold-int(W[:-1]@np.asarray(v[:-1],dtype=np.int64)))%P
        assert (np.asarray(v,dtype=np.int64)@W)%P==exact_fold
        return np.asarray(v,dtype=np.int64)
    try:
        z=literal(win)
        for i in np.flatnonzero(tau(win)):
            z=(z-int(tau(win)[i])*literal(top[i]))%P
    except errors as ex:
        out['carry_blocker']=repr(ex)
        save()
        return
    a=int(W@z%P)
    assert a==out['winner_final_L']
    K0=np.block([[G,z[:-1,None]],[np.array(corrected_end,dtype=np.int64)[None,:],z[-1:].reshape(1,1)]])
    unit=J.determinant(K0,P)*8949%P
    assert unit==out['combined_unit']
    x=42783*pow(a,-1,P)%P
    c1=(c-Q.T.inverse(G)@z[:-1]%P*x)%P
    b1=(b-x*tau(win)+sum(((c[i]-c1[i])*tau(k) for i,k in enumerate(piv)),start=np.zeros(42,dtype=np.int64)))%P
    assert (42783-x*a)%P==0
    out.update(winner_corrected_literal=z.tolist(),winner_coefficient_mod_prime=x,
               start=59,stop=60,panel_passed_by_unit=True,cumulative_passed=60,
               carried_basis=dict(unit=unit,btop=b1.tolist(),kernel_coefficients=[*c1.tolist(),x],
                                  corrected_kernel_square=K0.tolist(),kernel_pivots=[*piv,win],
                                  raw_cache=[(k,vals) for k,vals in raw.items()]),
               no_target_or_top_replay=True)
    save()


if __name__=='__main__':
    main()
