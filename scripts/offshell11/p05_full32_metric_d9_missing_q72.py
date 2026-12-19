#!/usr/bin/env python3
"""Finish only missing row-72 entries of six directions whose T is known zero."""
from argparse import ArgumentParser
from ast import literal_eval
from pathlib import Path
from time import monotonic
import json
import resource

import numpy as np

from p05_full32_metric_d9_alternative_final75 import (
    A,B,N,P,Q,ERRORS,inputs,Dual,old,load_fixed,T,F,inputs_fixed,fixed,A75,LAMBDA,SOURCE)

OLD='c780c1e0515fb666fec77f9981b43b921651dde69a580cbed0db45f1189cc8a4'
AUD='8434515fbf00b9b7c77909488d5dc6b448abc280f230736a1fdc63d875fbb525'
IND=[('scalar','21111',1),(T,'21111',0,3),(T,'22111',1,5),(T,'22111',1,6)]
MATCH=[
    (((T,'32111',0,0),1),((F,'32111',0,0),21843)),
    (((T,'32111',0,1),1),((F,'32111',0,1),21843)),
]


def alternative():
    d=Q.DOC/'p05_full32_metric_d9_genuine_alternative_final75-20261203'
    p=d.with_name(d.name+'-ledger.json');q=d.with_suffix('.json')
    assert (N.W.digest(p),N.W.digest(q))==(OLD,AUD)
    return A.load(p),A.load(q)


def main():
    pa=ArgumentParser(description=__doc__)
    pa.add_argument('out',type=Path)
    a=pa.parse_args()
    assert not a.out.exists()
    st=monotonic()
    alt,aa=alternative()
    f,fa=old()
    tr,_ta,_pre=fixed()
    _,b,_m,_ma=load_fixed()
    r72,_=inputs_fixed()
    assert aa['alternate_unit_75']==A75 and aa['target_residue']==SOURCE
    pairs={literal_eval(k):v for k,v in alt['combined_ledger_records'].items()}
    tri={tuple((tuple(k),int(c)) for k,c in r['terms']):r for r in tr['columns']}
    ww=np.asarray(f['reduced_functionals'][0],dtype=np.int64)
    W=np.flatnonzero(ww)
    assert (W+42).tolist()==[53,56,58,61,64,66,72]
    raw={tuple(k):v for k,v in b['raw_cache']}
    ids,ip,Tc,_=N.top_system()
    idx={k:i for i,k in enumerate(ids)}
    top=[ids[j] for j in ip]
    dt=lambda k:Tc[:,idx[k]]
    def query(k):
        v=raw.get(k)
        if v is not None and all(v[j] is not None for j in W):
            return [int(ww[W]@np.asarray([v[j] for j in W],dtype=np.int64)%P)]
    def oldraw(q,k):
        v=raw.get(k)
        u=np.flatnonzero(q)
        if v is not None and all(v[j] is not None for j in u):
            return int(q[u]@np.asarray([v[j] for j in u],dtype=np.int64)%P)
    ctl=alt['raw_corrected_control']
    # Check the literal final-direction sign on the nonzero raw control
    # without physically replaying that column.
    s=np.asarray(alt['s_functional'],dtype=np.int64)
    ck=tuple(ctl['id'])
    assert oldraw(s,ck)==ctl['raw']==35504
    assert ((ctl['raw']-sum(z['coefficient']*oldraw(s,tuple(z['id'])) for z in ctl['top_correction']))%P
            ==ctl['corrected']==0)
    words,_=inputs()
    d=Dual([words[42+j] for j in W],ww[None,W],query,check_left=False)
    tested72={tuple(r['id']) for r in r72['attempts'] if r['row']==72}
    zero_ind=[(tuple([(k,1)]),pairs[k]) for k in IND]
    zero_mat=[(x,tri[x]['values']) for x in MATCH]
    for k,z in zero_ind:
        assert z['T']==0
    for k,z in zero_mat:
        assert (z['73'],z['75'])==(0,0)
    out=dict(schema='p05-d9-missing-q72-v1',anchor=OLD,alt_audit=AUD,prime=P,
             unit75=A75,final_target=SOURCE,t_all_known_zero=True,direction_slope=LAMBDA,
             q72_functional=ww.tolist(),support=(W+42).tolist(),
             earlier_control=dict(id=ck,raw=35504,corrected=0),
             planned=[t for t,z in zero_ind+zero_mat],cases=[],skipped=[],
             no_T_S_c_or_source_top_replay=True)
    seen={}
    def save():
        out.update(seconds=monotonic()-st,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        z=a.out.with_suffix('.tmp')
        z.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
        z.replace(a.out)
    save()
    for combo,z in zero_ind+zero_mat:
        kind='individual' if len(combo)==1 else 'matched direct'
        if 'q72' in z or '72' in z:
            rr=z.get('q72',z.get('72'))
            out['skipped'].append(dict(terms=combo,existing_q72=rr))
            save()
            continue
        if any(k in tested72 for k,coef in combo):
            out['skipped'].append(dict(terms=combo,reason='earlier unchanged row-72 attempt'))
            save()
            continue
        rec=dict(terms=combo,form=kind,known_T=0)
        try:
            coeff=sum((int(c)*dt(k) for k,c in combo),start=np.zeros(42,dtype=np.int64))%P
            missing=[k for k,t in enumerate(top) if query(t) is None]
            assert not coeff[missing].any()
            rec['cancelled_uncached_indices']=missing
            sub=[dict(id=top[j],coefficient=int(coeff[j]),q72=query(top[j])[0]) for j in np.flatnonzero(coeff)]
            r=[]
            for k,coef in combo:
                if k not in seen:
                    assert k not in top and query(k) is None
                    yy,p=d.evaluate(k)
                    assert len(yy)==1 and p['combined_band_moves']<=Q.CAP
                    seen[k]=dict(id=k,raw=yy[0],proof=p)
                r.append(seen[k])
            x=(sum(c*u['raw'] for (k,c),u in zip(combo,r,strict=True))-
               sum(j['coefficient']*j['q72'] for j in sub))%P
            v=-LAMBDA*x%P
            rec.update(q72=x,S=v,raw_reads=r,top_correction=sub)
            if v:
                u=A75*v%P
                assert u
                out.update(unit76=u,verified_rows=list(range(76)),final_entry=v,
                           chosen_terms=combo,modular_coefficient=SOURCE*pow(v,-1,P)%P)
        except ERRORS as exc:
            rec['blocker']=repr(exc)
        out['cases'].append(rec)
        save()
        print(combo,rec.get('q72'),rec.get('S'),rec.get('blocker'),flush=True)
        if 'unit76' in out:
            return
    out['all_tested_complete_zero']=all(c.get('q72')==0 for c in out['cases'])
    out['no_image_exclusion']=True
    save()


if __name__=='__main__':
    main()
