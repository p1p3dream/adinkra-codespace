#!/usr/bin/env python3
"""Support-guided four-functional pilot for the fixed natural 72-pivot carry."""
from argparse import ArgumentParser
from collections import defaultdict
from pathlib import Path
from time import monotonic
import json
import resource

import numpy as np

from p05_full32_metric_d9_fold_64_66 import Dual
from p05_full32_metric_d9_fold_70 import A,B,J,N,P,Q,TARGET,ERRORS,inputs
from p05_full32_metric_b8_traceless_block import weight_multiplicity
from p05_full32_metric_b8_traceless_shapovalov import weyl,projection_form
from p05_full32_metric_d9_schur_continuation import mix

PANEL='35bca6a0ad95abcc59324d314278b8762db75768ea52ed70c32fb8c33b399759'
LEDGER='259acd400a4d72beae859cc0740293a402bdc22fcdc0db4f451ff12318aac1f2'
CARRY='b7267f8dc7e98eddd6dd5411d6c8972369dd3e11e3326d7c02dc9ccede88e2ee'
AUDIT='b68ffc70e5866b28675bdebe9f1b755225244f662f556f932596c0eeb1217a89'
Y=np.array([61550,64740,22866,61154],dtype=np.int64)
ROWS=range(72,76)
T='symmetric_traceless'
F='two_form'
S='scalar'
WE='weyl'

# Try at most two eligible right copies per ordinary support band. Encountering
# an actual arithmetic cap parks that band inside the folded reader.
DIRECT_BANDS={S:('22000','21111'),T:('22000','21111','22111')}
GAUGE_BANDS={S:('22111','22211','22000','22100','22222'),
             T:('21111','22100','22111','22210','22211','31110','31111','32100'),
             F:('31100','31110','31111','32100','33100','32200'),
             WE:('40000',)}
BUDGET=18
GAUGE_PER_BAND=2


def load_fixed():
    d=Q.DOC
    panel='p05_full32_metric_d9_genuine_panel72_joint-20261203'
    carry='p05_full32_metric_d9_genuine_row70_unit-20261203'
    names=(panel+'.json',panel+'-ledger.json',carry+'-ledger.json',carry+'.json')
    pp=[d/k for k in names]
    assert list(map(N.W.digest,pp))==[PANEL,LEDGER,CARRY,AUDIT]
    return tuple(map(A.load,pp))


def cost_profile(pack,h,gate):
    # Character presence alone is only a support screen, not a matrix read.
    # This counts actual folded packet supports weighted by target multiplicity.
    mt={}
    hits=np.zeros(4,dtype=np.int64)
    ext=hits.copy()
    pol=hits.copy()
    for i,_,w,q,e,_ in pack:
        if w not in mt:
            mt[w]=weight_multiplicity(h,w)
        m=mt[w]
        if m:
            hits[i]+=1
            ext[i]+=m*len(e)
            pol[i]+=m*len(q)
    return dict(surviving_packets_per_row=hits.tolist(),weighted_exterior_entries=ext.tolist(),
                weighted_polynomial_entries=pol.tolist(),surviving_weights=sum(bool(m) for m in mt.values()),
                eligible_rows=(np.flatnonzero(hits)+72).tolist(),
                support_work_proxy=int((ext+pol).sum())*gate)


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    a=ap.parse_args()
    assert not a.out.exists()
    st=monotonic()
    audit,base,c,ca=load_fixed()
    assert ca['natural_72'] and ca['unit']==61020
    assert audit['panels'][0]['literal_cells']==412 and audit['panels'][0]['residual']==Y.tolist()
    square=np.asarray(c['carried_basis']['corrected_kernel_square'],dtype=np.int64)
    K=np.asarray(base['corrected_old_kernel_offblock'],dtype=np.int64)
    L=K@Q.T.inverse(square)%P
    assert L.tolist()==base['old_row_elimination']
    W=np.column_stack((-L,np.eye(4,dtype=np.int64)))%P
    assert not (W@np.vstack((square,K))%P).any()
    use=np.flatnonzero(np.any(W,axis=0))
    words,_=inputs()
    ids,ip,Tc,_=N.top_system()
    ix={k:i for i,k in enumerate(ids)}
    top=[ids[i] for i in ip]
    tau=lambda k:Tc[:,ix[k]] if len(k)<5 else np.zeros(42,dtype=np.int64)
    raw={tuple(k):v for k,v in base['raw_cache']}
    memo={}
    def archive(k):
        if k in memo:
            return memo[k]
        v=raw.get(k)
        if v is not None and all(v[i] is not None for i in use):
            memo[k]=(W[:,use]@np.asarray([v[i] for i in use],dtype=np.int64)%P).tolist()
            return memo[k]
        return None
    def correct(k,v):
        x=np.asarray(v,dtype=np.int64)
        corrections=[]
        for j in np.flatnonzero(tau(k)):
            t=archive(top[j]);d=int(tau(k)[j])
            assert t is not None
            corrections.append(dict(id=top[j],coefficient=d,folded=t))
            x=(x-d*np.asarray(t,dtype=np.int64))%P
        return x.tolist(),corrections
    prior_complete={tuple(x['id']) for x in base['attempts'] if 'projected' in x}
    parked={tuple(x['id']) for x in base['attempts'] if 'blocker' in x}
    assert len(prior_complete)==47 and len(parked)==3
    barred=prior_complete | parked | {tuple(k) for k in base['old_kernel_pivots']} | set(top)
    out=dict(schema='p05-d9-support-guided-folded-72-75-v1',audit=PANEL,base_ledger=LEDGER,natural_carry=CARRY,
             old_unit=61020,chart=B.CHART,target_sha256=TARGET,prime=P,rows=list(ROWS),
             reduced_functionals=W.tolist(),literal_support=(42+use).tolist(),residual=Y.tolist(),
             retained_literal_cells=412,prior_completed_ids_excluded=len(prior_complete),
             parked_unchanged=sorted(parked),attempt_limit=BUDGET,profiles=[],attempts=[],
             no_source_or_top_replay=True)
    dual=Dual([words[42+i] for i in use],W[:,use],archive)
    def save():
        out.update(seconds=monotonic()-st,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        q=a.out.with_suffix('.tmp')
        q.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
        q.replace(a.out)
    save()
    # Nonzero raw control, independently archived top-corrected zero.
    ctl=(T,'22100',0,2)
    assert ctl in prior_complete and archive(ctl)==[0,0,45910,0]
    v,cert=dual.evaluate(ctl)
    cv,tx=correct(ctl,v)
    f,_,rr,_=dual.reader.high(*ctl[:2])
    inv=pow(projection_form(f,rr[ctl[3]],weyl(f,rr[ctl[3]])),-1,P)
    assert v==archive(ctl) and cv==[0]*4 and cert['right_norm_inverse']==inv
    out['cached_control']=dict(id=ctl,raw_folded=v,corrected=cv,top_correction=tx,norm_inverse=inv,proof=cert)
    save()
    print('cached sign and norm:',v,inv,flush=True)
    available=[]
    for d,mode0 in ((DIRECT_BANDS,'direct'),(GAUGE_BANDS,'full')):
        for typ,names in d.items():
            for lab in names:
                try:
                    f,le,ri,n=dual.reader.high(typ,lab)
                except ERRORS as exc:
                    out['profiles'].append(dict(band=(typ,lab,mode0),input_blocker=repr(exc)))
                    save()
                    continue
                mode=mode0
                if mode=='direct':
                    keys=[k for k in ids if k[:2]==(typ,lab) and k not in barred]
                    avail=[k for k in keys if all(archive(top[j]) is not None for j in np.flatnonzero(tau(k)))]
                else:
                    keys=[(typ,lab,i,j,mode) for j in range(len(ri)) for i in range(len(le))]
                    avail=[k for k in keys if k not in barred]
                band=dict(type=typ,highest=lab,mode=mode,input_pairs=len(le)*len(ri),genuine_ids_ready=avail,
                          absent_top_data=[k for k in keys if k not in avail and k not in barred])
                if avail:
                    try:
                        pack,_,=dual.packet_data(typ,mode,f)
                        prof=cost_profile(pack,tuple(map(int,lab)),1)
                    except ERRORS as exc:
                        band['packet_blocker']=repr(exc)
                    else:
                        band.update(prof)
                        if prof['eligible_rows']:
                            def keycost(k):
                                i,j=(k[2],k[3]) if len(k)>3 else divmod(k[2],len(ri))
                                right=ri[j]
                                if mode!='direct' and typ==T and j and any(
                                        archive((typ,lab,i,h,mode)) is None for h in range(j)):
                                    change=n['copy_normalization']['change_matrix']
                                    right=mix(ri,Q.T.inverse(np.asarray(change,dtype=np.int64))[j])
                                return (len(le[i])+len(right),j,i)
                            order=sorted(avail,key=keycost)
                            band['eligible_copy_costs']=[(k,keycost(k)) for k in order]
                            # Prefer a distinct right copy over a second left
                            # from the same shared right on this bounded pilot.
                            best={}
                            for k in order:
                                jj=k[3] if len(k)>3 else k[2]%len(ri)
                                best.setdefault(jj,k)
                            take=list(best.values())[:GAUGE_PER_BAND] if mode!='direct' else order[:3]
                            for j,k in enumerate(take):
                                sig=(j,-len(prof['eligible_rows']), prof['support_work_proxy']*max(1,keycost(k)[0]))
                                available.append((sig,k))
                out['profiles'].append(band)
                save()
    available.sort()
    # Limit this pass to distinct new copies, chosen by measured support
    # and multiplicity cost, with all four original residues retained.
    out['planned_ids']=[k for _,k in available[:BUDGET]]
    out['eligible_not_scheduled']=[k for _,k in available[BUDGET:]]
    save()
    gain=[]
    hits=[]
    for k in out['planned_ids']:
        assert k not in barred and k not in hits
        assert k not in parked
        hits.append(k)
        rec=dict(id=k)
        try:
            v,p=dual.evaluate(k)
            q,sub=correct(k,v)
            H=np.array([z['projected'] for z in gain]+[q],dtype=np.int64).T
            grows=Q.B.minor(H)['rank']>len(gain)
            rec.update(raw_folded=v,top_correction=sub,projected=q,proof=p,gain=grows)
            if grows:
                gain.append(rec)
            if len(k)==5:
                memo[k]=v
        except ERRORS as exc:
            rec['blocker']=repr(exc)
        out['attempts'].append(rec)
        M=np.array([z['projected'] for z in gain],dtype=np.int64).reshape(-1,4).T
        r=len(gain)
        aug=Q.B.minor(np.column_stack((M,Y)))['rank']
        out.update(projected_rank_lower=r,target_augmented_mod_prime=aug,
                   selected_ids=[z['id'] for z in gain],projected_pivot_cols=M.tolist())
        if r:
            selected=sorted(Q.B.minor(M)['rows'])
            assert len(selected)==r
            L0=J.determinant(M[selected],P)
            x=Q.T.inverse(M[selected])@Y[selected]%P
            resid=(Y-M@x)%P
            assert not resid[selected].any()
            out.update(subset=[72+j for j in selected],subset_unit=61020*L0%P,
                       subset_modular_coefficients=x.tolist(),residual_after_subset=resid.tolist(),
                       no_characteristic_zero_rank_ceiling=True)
            if r==4:
                out.update(joint_unit=61020*L0%P,full_76_square_by_unit=True)
        save()
        print(k,rec.get('projected'),rec.get('blocker'),'gain rank',r,flush=True)
        if r==4:
            return
    out['no_global_exclusion']=True
    save()


if __name__=='__main__':
    main()
