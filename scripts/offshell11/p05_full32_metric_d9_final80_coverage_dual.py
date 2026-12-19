#!/usr/bin/env python3
"""Join the final 80-row cache, then choose one unread normalized block."""
from argparse import ArgumentParser
from pathlib import Path
from time import monotonic
import json
import resource

import numpy as np

from p05_full32_metric_d9_final80_left0_31110 import (
    A,B,N,P,Q,ERRORS,inputs,FIRST,Dual,Budget,graph,build_masks,fused,literal_check,
    make_seeds,right_reverse,projection_form,compress,fold,fixed,fixed_q77,R79)
from p05_full32_metric_d9_folded_panel76_left1 import F
from p05_full32_metric_d9_schur_continuation import mix

T="symmetric_traceless"

AUD='ac7d4a9eb7c527afbf6b44e2c2ac4eba45a0542bbf13836cb63e56a6272c065a'
LEDGER='1f4f2c69308a2848067b394fd1bebd5fdde1ef2f1228cbcc7f1dc15542537352'
OLD21111='babf165a90e84b52bafd75d40767f30a4d8304543e6645a10bbf2cb322391d46'
OLD_TARGET=58748
SECTORS=[(F,'31100',0,0,'full'),(T,'21111',0,0,'full')]


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    x=p.parse_args()
    assert not x.out.exists()
    st=monotonic()
    a=Q.DOC/'p05_full32_metric_d9_genuine_final80_left0_31110-20261203'
    ap=a.with_suffix('.json');al=a.with_name(a.name+'-ledger.json')
    assert (N.W.digest(ap),N.W.digest(al))==(AUD,LEDGER)
    closed=A.load(ap);cl=A.load(al)
    assert closed['normalized_S']==[0]*4 and cl['fixed_left']==0
    z,q=fixed_q77()
    b,p76,ca,prior=fixed()
    w=np.asarray(q['residual_functional'],dtype=np.int64)
    assert w.tolist()==z['final_schur_vector'] and z['residual_mod_prime']==OLD_TARGET
    use=np.flatnonzero(w)
    assert len(use)==38
    raw={tuple(k):v for k,v in b['raw_cache']}
    ids,ip,Tc,_=N.top_system()
    top=[ids[i] for i in ip]
    ii={k:i for i,k in enumerate(ids)}
    def get(k):
        a=raw.get(k)
        if a is not None and all(a[j] is not None for j in use):
            return int(w[use]@np.asarray([a[j] for j in use],dtype=np.int64)%P)
    def join(k):
        if len(k)<5:
            if k not in ii:
                return None
            tau=Tc[:,ii[k]]
        else:tau=np.zeros(42,dtype=np.int64)
        v=get(k)
        if v is None:return None
        chi=[dict(id=top[j],coefficient=int(tau[j]),folded=get(top[j])) for j in np.flatnonzero(tau)]
        if any(t['folded'] is None for t in chi):
            return None
        return dict(id=k,raw=v,top_subtractions=chi,corrected=(v-sum(a['coefficient']*a['folded'] for a in chi))%P)
    evaluated={k:j for k in raw if (j:=join(k)) is not None}
    ctrl=evaluated[F,'31100',0,1]
    assert ctrl['raw']==20310 and ctrl['corrected']==0
    base76={tuple(k) for k in ca['carried_basis']['kernel_pivots']}
    assert all(evaluated[k]['corrected']==0 for k in base76)
    p47={tuple(v['id']) for v in b['attempts'] if 'projected' in v}
    assert len(p47)==47 and all(evaluated[k]['corrected']==0 for k in p47 if k in evaluated)
    frozen31110={(F,'31110',i,j,'full') for i in (0,1) for j in range(4)}
    assert FIRST in frozen31110
    # The selected left-1 triple vanishes by the actual q77 rows;
    # the four left-0 values come from the completed final-axis assay.
    assert all(v['S']==0 for v in cl['normalized_final_S_values'])
    out=dict(schema='p05-d9-final80-coverage-dual-v1',parent=AUD,prime=P,unit79=R79,
             target_residue=OLD_TARGET,cached_direct_control=ctrl,complete_raw_top_joins=list(evaluated.values()),
             explicitly_frozen_47=list(sorted(p47)),all_31110_parked=True,prior_different_axes_not_reused=True,
             no_old_axis_source_top_replay=True,options=[])
    cc=Budget(0)
    def save():
        out.update(seconds=monotonic()-st,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                   charged=cc.used,meter=cc.note())
        t=x.out.with_suffix('.tmp');t.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
        t.replace(x.out)
    def promote(v,how):
        zz=v['corrected'] if 'corrected' in v else v['S']
        assert zz
        u=R79*zz%P
        c=OLD_TARGET*pow(zz,-1,P)%P
        assert zz*c%P==OLD_TARGET
        out.update(unit80=u,exact_rows=list(range(80)),natural_append_sign=1,final_pivot=v,
                   new_modular_coefficient=c,production=how)
        save()
    save()
    for k,t in evaluated.items():
        if k not in base76|p47|frozen31110 and t['corrected']:
            promote(t,'archived raw/top join')
            return
    try:
        ww,_=inputs()
        words=[ww[i+42] for i in use]
        topframe=Dual(words,w[None,use],lambda v:None,check_left=False).reader
        f,*_=topframe.high(*SECTORS[0][:2])
        p=fold(Q.packets(f,True,words)+Q.packets(f,False,words),w[use],0)
        old_211=Q.DOC/'p05_full32_metric_d9_genuine_pruned_sector_dual-20261203.json'
        assert N.W.digest(old_211)==OLD21111
        prior_work=A.load(old_211)['block_moves']
        opts=[]
        for key in SECTORS:
            typ,name=key[:2]
            f,lo,hi,n=topframe.high(typ,name)
            assert len(lo)==1
            z,src=compress(p,tuple(map(int,name)),emit=True,nrows=1,work_cap=Q.CAP-cc.used)
            prep=sum(z['arithmetic_work'])
            cc.meter('sector_candidate_polynomial_preflight',prep)
            pack=[(0,w,w,dict(q),dict(e[0]),()) for w,q,e in src]
            pl=Q.FactoredPlan(f,tuple(map(int,name)),{r[2] for r in pack})
            rg=graph(pl,pack)
            room=[(typ,name,0,j,'full') for j in range(len(hi))]
            unread=[k for k in room if k not in evaluated and k not in p47]
            control=[k for k in room if k in base76]
            support=z['multiplicity_weighted_entries_after'][0]
            # A cost/coverage proxy. 31100 calibration is the previous
            # single-right final-type fold; 21111 is a whole-block route.
            reference=8996287 if typ==F else prior_work
            score=(reference+prep+support)/max(1,len(unread))
            out['options'].append(dict(shape=key[:2],new_ids=unread,cached_pivot_controls=control,
                         prep_moves=prep,weighted_exterior_after=support,
                         selected_descendant_nodes=len(rg[1]),reference_moves_on_different_axis=reference,
                         per_unread_proxy=score,proxy_not_current_cap_certificate=True))
            if unread:
                opts.append((score,key,f,lo,hi,n,pack,pl,rg,control,unread))
            save()
        _,key,f,lo,hi,n,pack,pl,rg,control,unread=min(opts,key=lambda x:x[0])
        typ,name=key[:2]
        assert typ==T and name=='21111'
        B.S.weyl=__import__('p05_full32_metric_b8_traceless_shapovalov',fromlist=['weyl']).weyl
        out.update(selected_block=key[:2],unread_pairs=len(unread),mask_progress={})
        save()
        d0,m,meta=build_masks(f,pl,pack,rg,cc,out['mask_progress'])
        out['memoized_masks']=meta
        save()
        v,ns=fused(f,pl,pack,lo[0],rg,d0,m,cc,out.setdefault('fused_progress',{}))
        del m,d0
        f0=x.out.with_name(x.out.stem+'-dots.json')
        f0.write_text(json.dumps(dict(left_packet_dots=[(j,p,t) for (j,p),t in sorted(v.items())]),
                                 sort_keys=True)+'\n')
        out['left_dot_digest']=N.W.digest(f0)
        save()
        dbg=literal_check(f,pl,pack,lo[0],rg[0],v,[j for j in ns if pl.path[j][1]>=0],cc)
        assert dbg.get('compared_nonzero') and dbg['root_path']
        out['literal_branch']=dbg
        sv,r=make_seeds(f,pl,rg[0],v,pack,Q.CAP-cc.used)
        cc.meter('right_seed_assembly',r['moves'])
        t,rc=right_reverse(f,pl,sv,cc)
        out.update(right_seeds=r,right=rc)
        pm=n['copy_normalization']
        I=Q.T.inverse(np.asarray(pm['change_matrix'],dtype=np.int64))
        norm=np.diag(np.asarray(pm['original_highest_copy_gram'],dtype=np.int64))
        vals=[]
        for j,u in enumerate(hi):
            k=(typ,name,0,j,'full')
            r=mix(hi,I[j])
            w0=B.S.weyl(f,r)
            cc.meter('raw_native_norm_entries',len(w0))
            assert projection_form(f,r,w0)==int(norm[j])
            cc.meter('raw_highest_pairing_entries',len(r))
            q0=sum(c*t.get(k0,0) for k0,c in r.items())*pow(int(norm[j]),-1,P)%P
            vals.append(dict(id=k,S=q0,norm_inverse=pow(int(norm[j]),-1,P),new=k in unread))
        for q0 in vals:
            if tuple(q0['id']) in control:assert q0['S']==0
        out['all_normalized_S_values']=vals
        h=next((q0 for q0 in vals if q0['new'] and q0['S']),None)
        if h:
            promote(h,'new whole-block dual')
            return
        out['selected_block_modular_zero_only']=True
    except ERRORS as e:
        out['blocker']=repr(e)
    save()


if __name__=='__main__':
    main()
