#!/usr/bin/env python3
"""Directly test a new left block against the measured row-77 Schur functional."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from time import monotonic
import json
import resource

import numpy as np

from p05_full32_metric_d9_folded_panel76_q77 import (
    A,B,N,P,Q,ERRORS,inputs,FIRST,Dual,Budget,graph,build_masks,fused,literal_check,
    make_seeds,right_reverse,projection_form,compress,fold,fixed,read_triple,R79)

AUD='81c13b481f852487be1741da3ee16ec8e2f98e1a0f9551e4dedaed31db2be7a1'
LEDGER='8dd5fd019986c4726cf6b9268efb2a814b8e4fe226a14fbfcdf7689cfc357a23'
NEW=(FIRST[0],FIRST[1],0,0,'full')


def fixed_q77():
    p=Q.DOC/'p05_full32_metric_d9_genuine_folded_panel76_q77-20261203'
    a=p.with_suffix('.json');b=p.with_name(p.name+'-ledger.json')
    assert tuple(map(N.W.digest,(a,b)))==(AUD,LEDGER)
    return A.load(a),A.load(b)


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    assert not a.out.exists()
    st=monotonic()
    c,q=fixed_q77()
    s,_=read_triple()
    base,_,_,_=fixed()
    H=np.asarray(s['natural_rows'],dtype=np.int64)
    W=np.column_stack((-np.asarray(base['old_row_elimination'],dtype=np.int64),np.eye(4,dtype=np.int64)))%P
    z=np.asarray(q['q77_raw_triple'],dtype=np.int64)
    l=np.asarray(q['residual_offsets_on_triple'],dtype=np.int64)
    assert not ((z+l@H)%P).any()
    w=np.asarray(q['residual_functional'],dtype=np.int64)
    assert np.array_equal(w,(W[1]+l@W[[0,2,3]])%P)
    assert c['retained_unit79']==R79==20923 and c['residual_mod_prime']==58748
    r0=next(v for k,v in base['raw_cache'] if tuple(k)==FIRST)
    assert w@r0%P==0
    b47={tuple(x['id']) for x in base['attempts']}
    assert len(b47)==47 and all((NEW[0],NEW[1],0,j,'full') not in b47 for j in range(4))
    use=np.flatnonzero(w)
    words,_=inputs()
    lut=[words[j+42] for j in use]
    reader=Dual(lut,w[None,use],lambda k:None,check_left=False).reader
    f,lo,hi,n=reader.high(*NEW[:2])
    assert len(lo[0])==340
    out=dict(schema='p05-d9-final80-left0-31110-v1',q77_audit=AUD,q77_ledger=LEDGER,
             fixed_left=0,prime=P,retained79=R79,residual_final=58748,prior_47_not_replayed=True,
             distinct_final_S_axis=True,excluded_left1_pivots=True,cap_per_this_contraction=Q.CAP,
             final_literal_functional=w.tolist(),
             seed=dict(highest_receipt=n['E'],
                       sparse_seed_digest=sha256(json.dumps(sorted(lo[0].items()),separators=(',',':')).encode()).hexdigest()),
             fused_progress={})
    cc=Budget(0)
    def save():
        out.update(seconds=monotonic()-st,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                   charged=cc.used,meter=cc.note())
        u=a.out.with_suffix('.tmp');u.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
        u.replace(a.out)
    save()
    try:
        pp=Q.packets(f,True,lut)+Q.packets(f,False,lut)
        h=tuple(map(int,NEW[1]))
        z,sx=compress(fold(pp,w[use],0),h,emit=True,nrows=1)
        cc.meter('polynomial_compression',sum(z['arithmetic_work']))
        pk=[(0,i,i,dict(a),dict(e[0]),()) for i,a,e in sx]
        pl=Q.FactoredPlan(f,h,{r[2] for r in pk})
        rg=graph(pl,pk)
        d,m,info=build_masks(f,pl,pk,rg,cc,{})
        out.update(compression=z,mask=info,moves_before_fused=cc.used)
        save()
        v,ns=fused(f,pl,pk,lo[0],rg,d,m,cc,out['fused_progress'])
        del d,m
        cp=a.out.with_name(a.out.stem+'-dots.json')
        cp.write_text(json.dumps(dict(pre_normalization=[(a,b,c) for (a,b),c in sorted(v.items())]),
                                 sort_keys=True)+'\n')
        out['left_dot_digest']=N.W.digest(cp)
        save()
        ck=literal_check(f,pl,pk,lo[0],rg[0],v,[j for j in ns if pl.path[j][1]>=0],cc)
        assert ck.get('compared_nonzero') and ck['root_path']
        out['literal_branch']=ck
        v0,r0=make_seeds(f,pl,rg[0],v,pk,Q.CAP-cc.used)
        cc.meter('right_seed_assembly',r0['moves'])
        v1,r1=right_reverse(f,pl,v0,cc)
        out.update(right_seeds=r0,right_transpose=r1,abstract_work=pl.work)
        vals=[]
        norms=n['copy_normalization']['unit_norms']
        for j,k in enumerate(hi):
            r=B.S.weyl(f,k)
            cc.meter('native_norm_control',len(r))
            assert projection_form(f,k,r)==norms[j]
            cc.meter('right_highest_pairing',len(k))
            t=sum(v1.get(m,0)*c for m,c in k.items())*pow(norms[j],-1,P)%P
            vals.append(dict(id=(NEW[0],NEW[1],0,j,'full'),norm_inverse=pow(norms[j],-1,P),S=t))
        out['normalized_final_S_values']=vals
        t=next((x for x in vals if x['S']),None)
        if t:
            out.update(final_pivot=t,unit80=R79*t['S']%P,
                       modular_new_coefficient=58748*pow(t['S'],-1,P)%P,
                       natural_row_sort_sign=1,exact_natural_rows=list(range(80)))
        else:
            out['this_left_modular_zero_only']=True
    except ERRORS as e:
        out['blocker']=repr(e)
    save()


if __name__=='__main__':
    main()
