#!/usr/bin/env python3
"""Independent arithmetic replay of a row-72-first folded continuation."""
from argparse import ArgumentParser
from pathlib import Path
import json

import numpy as np

from p05_full32_metric_d9_fold_row72_first import A,J,N,P,Q,ROWS,RHO,OLD_AUDIT,OLD_LEDGER,load_fixed,old


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('ledger',type=Path)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    assert not a.out.exists()
    s=A.load(a.ledger)
    f,fa=old()
    _,b,m,ma=load_fixed()
    assert (s['panel'],s['folded_panel'])==(OLD_AUDIT,OLD_LEDGER)
    assert s['start_unit']==RHO and fa['subset_unit']==RHO
    G=np.asarray(m['carried_basis']['corrected_kernel_square'],dtype=np.int64)
    K=np.asarray(b['corrected_old_kernel_offblock'],dtype=np.int64)
    W0=np.column_stack((-(K@Q.T.inverse(G)%P),np.eye(4,dtype=np.int64)))%P
    assert W0.tolist()==f['reduced_functionals']
    assert fa['selected_ids']==[['scalar','22000',0]] and f['projected_pivot_cols']==[[0],[0],[57847],[0]]
    assert RHO==J.determinant(G,P)*8949*57847%P
    assert np.count_nonzero(W0[0])==s['isolated72_support']==7
    assert fa['cached_norm_inverse']==s['cached_control_without_replay']['right_norm_inverse']==22560
    arp={tuple(k):v for k,v in b['raw_cache']}
    ids,ip,Tc,_=N.top_system()
    top=[ids[i] for i in ip]
    where={k:i for i,k in enumerate(ids)}
    def value(w,k):
        use=np.flatnonzero(w)
        v=arp[k]
        return int(w[use]@np.asarray([v[i] for i in use],dtype=np.int64)%P)
    z=s['cached_control_without_replay']
    assert [value(w,tuple(z['id'])) for w in W0]==z['four_values']==[0,0,45910,0]
    prior=set(tuple(x['id']) for ss in (b,f) for x in ss['attempts'])
    prior.update(tuple(k) for k in b['old_kernel_pivots'])
    prior.update(tuple(k) for k in fa['selected_ids'])
    prior.update(top)
    assert prior==set(map(tuple,s['prior_ids_excluded']))
    def verify(r,w):
        assert r['functional']==w.tolist()
        k=tuple(r['id'])
        t=Tc[:,where[k]] if len(k)<5 else np.zeros(42,dtype=np.int64)
        t0=r['top_correction']
        assert [(tuple(z['id']),z['weight']) for z in t0]==[(top[j],t[j]) for j in np.flatnonzero(t)]
        assert all(value(w,tuple(q['id']))==q['folded'] for q in t0)
        v=(r['raw']-sum(q['weight']*q['folded'] for q in t0))%P
        assert r['corrected']==v
        p=r['proof']
        assert len(p['dual'])==1 and p['combined_band_moves']<=Q.CAP
        assert p['dual'][0]['peak']<=2_000_000 and not p['control_left']
        if p['restored']:
            rs=p['restored']
            den=rs.get('orthogonal_norm',rs.get('raw_norm',rs.get('norm')))
            assert pow(den,-1,P)==p['right_norm_inverse']
        return v
    W={j:W0[j-72].copy() for j in ROWS}
    y=dict(zip(ROWS,(61550,64740,61154),strict=True))
    unit=RHO
    order=[*range(72),74]
    checked=[]
    used=set()
    pending=iter(s['gains'])
    aux=iter(s['cross_reads'])
    frozen=False
    for r in s['attempts']:
        k=tuple(r['id'])
        j=r['row']
        assert not (k in prior or k in used)
        used.add(k)
        if 'blocker' in r:
            continue
        q=verify(r,W[j])
        checked.append((j,k,q))
        if not q:
            continue
        gain=next(pending)
        sign=(-1)**sum(i>j for i in order)
        assert gain['id']==r['id'] and gain['row']==j
        assert gain['read']==q and gain['old_unit']==unit and gain['natural_sign']==sign
        unit=unit*q*sign%P
        order.append(j)
        assert gain['unit']==unit and gain['pre_elimination_target']==y[j]
        coef=y.pop(j)*pow(q,-1,P)%P
        assert coef==gain['modular_correction']
        w=W.pop(j)
        for cross in sorted(W):
            cr=next(aux)
            assert cr['id']==r['id'] and cr['row']==cross
            if 'blocker' in cr:
                frozen=True
                break
            v=verify(cr,W[cross])
            W[cross]=(W[cross]-v*pow(q,-1,P)*w)%P
            y[cross]=(y[cross]-v*coef)%P
        if frozen:
            break
    assert next(pending,None) is next(aux,None) is None
    assert s['residual_unknown']==frozen and s['unit']==unit
    assert s['row_order']==order and s['common_rows']==sorted(order)
    assert s['open_functionals']=={str(j):w.tolist() for j,w in W.items()}
    assert s['live_residual']=={str(j):v for j,v in y.items()}
    assert not s['attempts'] or s['attempts'][0]['row']==72
    out=dict(schema='p05-d9-folded-row72-first-audit-v1',ledger=N.W.digest(a.ledger),parent=OLD_AUDIT,
             prime=P,common_rows=sorted(order),unit=unit,checked=checked,closed=sum(bool(q) for _,_,q in checked),
             gains=s['gains'],cross_reads=s['cross_reads'],residual_unknown=frozen,residual=y,
             attempted_by_row={j:sum(r['row']==j for r in s['attempts']) for j in ROWS},
             failed=[r for r in s['attempts'] if 'blocker' in r],cache_verified_without_replay=True,
             no_ch_zero_upper_bound=True,seconds=s['seconds'],rss_bytes=s['rss_bytes'])
    a.out.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    main()
