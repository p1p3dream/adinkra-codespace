#!/usr/bin/env python3
"""Compute the final 76-row directional test with rank-compressed right packets."""
from argparse import ArgumentParser
from pathlib import Path
from time import monotonic
import json
import resource

import numpy as np

from p05_full32_metric_d9_triangular_73_75 import (
    A,B,J,N,P,Q,TARGET,ERRORS,inputs,Dual,old,load_fixed,T,F,S,inputs_fixed,ROWS,PIVOT,ENTRY)
from p05_full32_metric_d9_shared_q_cross_preflight import compress
from p05_full32_metric_d9_momentum_transpose_d2 import left_transpose
from p05_full32_metric_d9_schur_continuation import mix

TRI='1ad3e4701d206001edc5e362291c279c4d30b7dd80b6d2bcbfb0eb2343058261'
AUDIT='7c7c3122748226fcc7f58accbfa9db739ab6bba1e917fcb92bc0ac0b444aa8ee'
PRE='891b5d34a41c5f2237034e50f44a38aad2b328c8874baa96be602fd81d6b557b'
P75=(F,'31100',0,2,'full')
SLOPE=16953
Y=684
C0=1306
U75=3759
CANDS=[(F,'31111',0,1,'full'),(F,'31110',0,1,'full'),(F,'31100',0,1,'full'),
       (T,'21111',0,1,'full'),(T,'31111',0,1,'full'),(F,'31111',0,2,'full'),
       (T,'22111',0,5),(T,'31110',0,3,'full'),(F,'32100',0,1,'full')]
LIVE_CAP=2_000_000


def fixed():
    d=Q.DOC/'p05_full32_metric_d9_genuine_triangular_73_75-20261203'
    ps=[d.with_name(d.name+q) for q in ('-ledger.json','.json','-cross-preflight.json')]
    assert list(map(N.W.digest,ps))==[TRI,AUDIT,PRE]
    return tuple(map(A.load,ps))


def outgoing(f,h,src,coeffs):
    """Evaluate the compressed exterior factor at the desired row covector."""
    mv=0
    out=[]
    for w,q,es in src:
        assert len(es)==len(coeffs)
        e={}
        for ell,k in zip(es,coeffs,strict=True):
            if k%P:
                mv+=len(ell)
                for u,t in ell:Q.B.push(e,u,int(k)*t)
        if e:out.append((0,w,w,dict(q),e,()))
    return out,mv


class Compressed:
    def __init__(self,words,W,coeffs,cache):
        self.words=words
        self.W=W
        self.coeffs=coeffs
        self.cache=cache
        self.d=Dual(words,W,cache,check_left=False)
        self.packet={}
        self.solvers={}
        self.latest_preflight=None

    def prep(self,k):
        typ,lab,i,*tail=k
        mode=tail[-1] if len(tail)==2 else 'direct'
        h=tuple(map(int,lab))
        f,lo,hi,n=self.d.reader.high(typ,lab)
        addr=k[:2]+(mode,)
        if addr not in self.packet:
            p,bulk=self.d.packet_data(typ,mode,f)
            stat,src=compress(p,h,emit=True,nrows=len(self.coeffs))
            pp,m=outgoing(f,h,src,self.coeffs)
            assert sum(len(t[3])+len(t[4]) for t in pp)<=LIVE_CAP
            rec=dict(compression=stat,combine_moves=m,packet_count=len(pp),raw_packets=bulk,
                     pre_moves=sum(stat['arithmetic_work'])+m)
            if rec['pre_moves']>=Q.CAP:
                raise RuntimeError(('compressed preparation exhausted move cap',rec['pre_moves']))
            self.packet[addr]=pp,rec
        return f,lo,hi,n,self.packet[addr],addr

    def read(self,k,published=None):
        f,lo,hi,n,(pp,rec),addr=self.prep(k)
        self.latest_preflight=rec
        if published is not None:
            z=rec['compression']
            assert z['compressed_packet_digest']==published['compressed_packet_digest']
            assert z['shared_packets_after']==published['shared_packets_after']==210
            assert z['packet_count_before']==published['packet_count_before']==14027
            assert z['arithmetic_work']==published['arithmetic_work']
        if not pp:
            raise ValueError(('no compressed packet overlap',k))
        if addr not in self.solvers:
            self.solvers[addr]=Q.FactoredPlan(f,tuple(map(int,k[1])),{r[2] for r in pp})
        pl=self.solvers[addr]
        i,j=(k[2],k[3]) if len(k)>3 else divmod(k[2],len(hi))
        rv=hi[j]
        norm=None
        if len(k)==5 and k[0]==T:
            pm=n['copy_normalization']
            u=Q.T.inverse(np.asarray(pm['change_matrix'],dtype=np.int64))[j]
            if j:rv=mix(hi,u)
            norm=pm['original_highest_copy_gram'][j][j]
        elif k[0]==F:
            norm=n['copy_normalization']['unit_norms'][j]
        m0=rec['pre_moves']
        if k[0]==S:
            rhs,b=Q.scalar_right(f,pl,rv,pp,Q.CAP-m0)
        elif len(k)<5 and int(k[1][0])>2:
            rhs,b=B.factored_read_right(f,pl,rv,pp,Q.CAP-m0,weyl_form=B.S.weyl)
        else:
            rhs,b=B.S.full_right(f,pl,rv,pp,Q.CAP-m0)
        if norm is not None:
            inverse=b['norm_inverse'] if 'norm_inverse' in b else pow(b['full_highest_norm'],-1,P)
            assert inverse==pow(norm,-1,P)
        if published is not None:
            assert b['norm_inverse']==52642
        v,c=left_transpose(f,pl,[lo[i]],pp,rhs,Q.CAP-m0-b['moves'])
        total=m0+b['moves']+c['moves']
        assert total<=Q.CAP
        return v[0],dict(**rec,right=b,left=c,proof_highest=n,norm=norm,
                        abstract_gram_work=pl.work,total_moves=total)


def main():
    pa=ArgumentParser(description=__doc__)
    pa.add_argument('out',type=Path)
    a=pa.parse_args()
    assert not a.out.exists()
    st=monotonic()
    tr,ta,pre=fixed()
    fo,fa=old()
    _,b,m,_=load_fixed()
    rr,ra=inputs_fixed()
    c72=rr['gains'][0]
    assert c72['read']==ENTRY==23727 and c72['modular_correction']==C0
    assert ra['unit']==55194 and ta['certificates']['73']['natural_unit']==U75
    qp=next(g for g in tr['columns'] if g['terms']==[[list(P75),1]])
    assert qp['values']=={'72':0,'73':56144,'75':51186}
    assert 51186*pow(56144,-1,P)%P==SLOPE
    assert (61154-SLOPE*64740)%P==Y
    w0=np.asarray(fo['reduced_functionals'],dtype=np.int64)
    assert pre['rows']==[73,75] and pre['id']==list(PIVOT)
    W=w0[[1,3]]
    v=(W[1]-SLOPE*W[0])%P
    u=w0[0]
    off=np.flatnonzero(np.any(W,axis=0))
    wus=np.flatnonzero(u)
    word,_=inputs()
    ar={tuple(k):v for k,v in b['raw_cache']}
    def dot(w,k):
        v=ar.get(k)
        use=np.flatnonzero(w)
        if v is not None and all(v[i] is not None for i in use):
            return [int(w[use]@np.asarray([v[i] for i in use],dtype=np.int64)%P)]
    # Cached nonzero raw pair anchors the two coordinate signs before
    # the first compressed descendant is computed. No read repeated.
    ctl=(F,'31100',0,1)
    rawcontrol=[dot(x,ctl)[0] for x in W]
    assert rawcontrol==[0,35504] and dot(v,ctl)==[35504]
    assert dot(w0[2],ctl)==[55398]
    s2=Compressed([word[42+i] for i in off],W[:,off],(-SLOPE,1),lambda k:dot(v,k))
    sl=Compressed([word[42+i] for i in wus],u[None,wus],(1,),lambda k:dot(u,k))
    ids,ip,Tc,_=N.top_system()
    ix={k:j for j,k in enumerate(ids)}
    tops=[ids[j] for j in ip]
    tau=lambda k:Tc[:,ix[k]] if len(k)<5 else np.zeros(42,dtype=np.int64)
    oldfull={tuple(q['id']) for s in (b,fo,rr) for q in s['attempts'] if 'blocker' not in q}
    oldfull.update(tuple(k) for k in b['old_kernel_pivots'])
    oldfull.update(tops)
    oldfull|={P75,PIVOT}
    # An earlier lower pair may already determine T even if q72 was
    # never read. Retain those cells without issuing their read again.
    cached_columns={}
    for z in tr['columns']:
        if len(z['terms'])==1 and z['terms'][0][1]==1:
            k=tuple(z['terms'][0][0])
            r=z['values']
            if '73' in r and '75' in r:
                cached_columns[k]=((r['75']-SLOPE*r['73'])%P,r.get('72'))
    out=dict(schema='p05-d9-single-transverse75-v1',parent_triangular=TRI,reference_compression=PRE,
             chart=B.CHART,target_sha256=TARGET,prime=P,retained_unit=U75,
             direction_slope=SLOPE,target_before_c=Y,unit72=ENTRY,c72_coefficient=C0,
             t_functional=v.tolist(),q72_functional=u.tolist(),cached_fold=dict(id=ctl,cross_pair=rawcontrol,t=35504),
             direction_pivot_zero=True,attempts=[],no_source_top_or_completed_replay=True)
    def save():
        out.update(seconds=monotonic()-st,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        x=a.out.with_suffix('.tmp');x.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
        x.replace(a.out)
    save()
    print('read only T(c) first',flush=True)
    try:
        t,detail=s2.read(PIVOT,pre)
    except ERRORS as exc:
        t=None
        out['initial_Tc_blocker']=repr(exc)
        out['initial_Tc_preflight']=s2.latest_preflight
    else:
        out['T_of_31111']=t
        out['T_of_31111_proof']=detail
        out['T_of_31111_over_23727']=t*pow(ENTRY,-1,P)%P
        out['remaining_modular_target']=(Y-C0*t)%P
    save()
    print('T(c)',t,out.get('remaining_modular_target'),out.get('initial_Tc_blocker'),flush=True)
    def rd(k,w,p):
        z=tau(k)
        sub=[dict(id=tops[j],coefficient=int(z[j]),folded=dot(w,tops[j])[0]) for j in np.flatnonzero(z)]
        q,dp=p.read(k)
        return dict(corrected=(q-sum(v['coefficient']*v['folded'] for v in sub))%P,
                    raw=q,top_correction=sub,proof=dp)
    for k in CANDS:
        if k in oldfull:continue
        res=dict(id=k)
        try:
            old_pair=cached_columns.get(k)
            if old_pair is not None:
                res['cached_T_from_lower_rows']=old_pair[0]
                v1=old_pair[0]
            else:
                res['T']=rd(k,v,s2)
                v1=res['T']['corrected']
            if t is not None and v1==0 and not t:
                res['quick_zero']=True
            else:
                res['q72']=rd(k,u,sl)
                v0=res['q72']['corrected']
                if v0==0 or t is not None:
                    z=(v1-v0*(0 if t is None else t)*pow(ENTRY,-1,P))%P
                    res['L']=z
                    if z:
                        out.update(full_76=True,new_column=k,full_natural_unit=U75*z%P,
                                   quotient_entry=z,certified_rows=list(range(76)))
                        if t is not None:
                            out['candidate_modular_coefficient']=out['remaining_modular_target']*pow(z,-1,P)%P
        except ERRORS as exc:
            res['blocker']=repr(exc)
        out['attempts'].append(res)
        save()
        print(k,res.get('T',{}).get('corrected'),res.get('q72',{}).get('corrected'),
              res.get('L'),res.get('blocker'),flush=True)
        if out.get('full_76'):
            print('unit76',out['full_natural_unit'],flush=True)
            return
    out['bounded_candidate_queue_complete']=True
    out['no_rank_ceiling']=True
    save()


if __name__=='__main__':
    main()
