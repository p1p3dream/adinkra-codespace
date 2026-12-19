#!/usr/bin/env python3
"""The distinct, unread left 1 of 31110, using fused signed propagation once."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from time import monotonic
import json
import resource

import numpy as np

from p05_full32_metric_d9_fused_left0_31110 import (
    A,B,N,P,Q,ERRORS,inputs,alternative,F,Compressed,Budget,graph,build_masks,
    literal_check,make_seeds,ID,CHARGE,REMAIN,ORIG,fused,right_reverse,projection_form)

ANCHOR='ef27ced9311a6fee7e4b5e11bae6d8d742ceb5960afe88a2ca41642e9f1c4a88'
LEDGER='df4ad35aff2b19d45f9210958a600bf587d9cd7e931f61f5619026a993261eb8'


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    assert not a.out.exists()
    st=monotonic()
    path=Q.DOC/'p05_full32_metric_d9_genuine_fused_left0_31110-20261203'
    v=path.with_suffix('.json');ctl=path.with_name(path.name+'-ledger.json')
    assert (N.W.digest(v),N.W.digest(ctl))==(ANCHOR,LEDGER)
    q=A.load(v);z=A.load(ctl)
    assert q['all_four_reads_completed'] and q['normalized_S']==[0]*4
    assert q['fixed_left']==0 and q['remaining_left']==1 and q['mask_charge']==CHARGE
    assert z['total_charged']==11606266
    d=Q.DOC/'p05_full32_metric_d9_genuine_memoized_31110-20261203-ledger.json'
    assert N.W.digest(d)==ORIG
    prior=A.load(d)
    assert prior['moves_after_masks']==CHARGE and Q.CAP-CHARGE==REMAIN
    ext,alt=alternative()
    W=np.asarray(ext['s_functional'],dtype=np.int64)
    j=np.flatnonzero(W)
    words,_=inputs()
    cache=Compressed([words[42+i] for i in j],W[None,j],(1,),lambda k:None)
    cc=None
    out=dict(schema='p05-d9-fused-two-form-31110-left1-v1',parent=ANCHOR,left0_not_replayed=True,
             fixed_left=1,mask_and_preparation_charge=CHARGE,remaining_original_budget=REMAIN,
             retained_unit=34532,no_joint_forecast_or_edge_spool=True,prime=P,fused_progress={})
    def save():
        out.update(seconds=monotonic()-st,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        if cc:
            out.update(total_charged=cc.used,counters=cc.note())
        s=a.out.with_suffix('.tmp');s.write_text(json.dumps(out,sort_keys=True,indent=2)+'\n')
        s.replace(a.out)
    save()
    try:
        f,lo,hi,n,(pk,p0),_=cache.prep(ID)
        assert len(lo)==2 and len(hi)==4 and len(lo[1])==792
        seed=lo[1]
        out['fixed_seed']=dict(id=[F,'31110',1],highest_exterior_receipt=n['E'],nnz=len(seed),
                               literal_sparse_sha256=sha256(json.dumps(sorted(seed.items()),
                                                         separators=(',',':')).encode()).hexdigest())
        cc=Budget(p0['pre_moves'])
        pl=Q.FactoredPlan(f,(3,1,1,1,0),{p[2] for p in pk})
        rg=graph(pl,pk)
        data,mask,meta=build_masks(f,pl,pk,rg,cc,{})
        assert cc.used==CHARGE and meta==prior['memoized_masks']
        out['mask_metadata_matches']=True
        save()
        vd,where=fused(f,pl,pk,seed,rg,data,mask,cc,out['fused_progress'])
        # Durable normal-form packet dots, written before any normalization
        # or right transpose. The two left seed identities are distinct.
        dp=a.out.with_name(a.out.stem+'-dots.json')
        dp.write_text(json.dumps(dict(left=1,seed=out['fixed_seed'],
                           packet_dots=[(j,p,x) for (j,p),x in sorted(vd.items())],charged=cc.used),
                          sort_keys=True)+'\n')
        out['left_dots_sha256']=N.W.digest(dp)
        save()
        stat=literal_check(f,pl,pk,seed,rg[0],vd,[j for j in where if pl.path[j][1]>=0],cc)
        assert stat.get('compared_nonzero') and stat['root_path']
        out['literal_packet_check']=stat
        norms=n['copy_normalization']['unit_norms']
        assert norms==z['native_norms']==[13051,37000,47986,50510]
        for j,r in enumerate(hi):
            w0=B.S.weyl(f,r)
            cc.meter('native_right_norm_controls',len(w0))
            assert norms[j]==projection_form(f,r,w0)
        out['native_norms']=norms
        save()
        sv,v0=make_seeds(f,pl,rg[0],vd,pk,Q.CAP-cc.used)
        cc.meter('right_seed_assembly',v0['moves'])
        out['right_seeds']=v0
        save()
        del data,mask
        v1,pf=right_reverse(f,pl,sv,cc)
        rr=[]
        for j,r in enumerate(hi):
            cc.meter('native_right_highest_pairing',len(r))
            ni=pow(norms[j],-1,P)
            t=sum(c*v1.get(k,0) for k,c in r.items())*ni%P
            rr.append(dict(id=(F,'31110',1,j,'full'),S=t,norm_inverse=ni))
        out.update(right_transpose=pf,four_normalized_S_values=rr,abstract_work=pl.work)
        z=next((r for r in rr if r['S']),None)
        if z:
            out.update(natural_unit76=34532*z['S']%P,gain=z,exact_rows=list(range(76)),
                       modular_coefficient=alt['target_residue']*pow(z['S'],-1,P)%P)
        else:
            out['all_eight_31110_zero_mod_prime_only']=True
    except ERRORS as e:
        out['blocker']=repr(e)
        out['park_without_unchanged_retry']=True
    save()


if __name__=='__main__':
    main()
