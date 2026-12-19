#!/usr/bin/env python3
"""Verify all narrow quotient values from the signed fold and literal cache."""
from argparse import ArgumentParser
from pathlib import Path
import json
import numpy as np

from p05_full32_metric_d9_panel100_103_two_functionals import (
    A, DOC, P, Q, N, L, AUDIT, SUPERSEDED, CORRECTED, D410, context, d9, sha,
)


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('corrected',type=Path)
    ap.add_argument('tail',type=Path)
    x=ap.parse_args()
    assert sha(x.corrected)==CORRECTED
    a,b=A.load(x.corrected),A.load(x.tail)
    assert b['continued_from']==CORRECTED and a['parent_audit']==b['parent_audit']==AUDIT
    assert all(p['reused_raw_weighted_reads']==SUPERSEDED for p in (a,b))
    prior=d9('panel100_103_weyl_roster_audit')
    assert sha(prior)==AUDIT
    c=DOC/'p05_full32_metric_d9_materialized_100_weyl_roster-20261203.json'
    _,_,rows,wr,top,piv,raw,R,E,U,T,_,W,C,r=context(c,100)
    y=(L@r%P).tolist()
    assert rows==a['rows']==b['rows']==[100,101,102,103] and a['target']==b['target']==y
    assert np.array_equal(C@U%P,W@R%P)
    old=[g['vector'] for g in A.load(prior)['tested']]
    assert not (L@np.array(old).T%P).any()
    D=L@W%P
    H=L@C%P
    ids0,ix,T0,topref=N.top_system()
    assert [ids0[j] for j in ix]==top and topref==a['top_system']==b['top_system']
    t0={k:U@T0[:,i]%P for i,k in enumerate(ids0)}
    bd=next(p for p in a['preflight'] if p['ids']==a['corrected_saved_21111']['ids'])
    assert all(len(raw[tuple(k)][:42])==42 for k in bd['ids'])
    def rec(d,raw_reads):
        assert d['mode']=='weyl' or len(raw_reads)==len(d['ids'])
        vals=[]
        for i,k in enumerate(map(tuple,d['ids'])):
            j=np.array([v or 0 for v in (raw.get(k,[])+[None]*len(wr))[:len(wr)]])
            off=np.zeros(2,dtype=np.int64) if d['mode']=='weyl' else D@j
            if d['mode']=='direct':
                off-=H@t0[k]
            assert (off%P).tolist()==d['cached_part'][i]
            vals.append((k,((np.asarray(raw_reads[i])+off)%P).tolist()))
        return vals
    reads=dict(rec(bd,a['corrected_saved_21111']['raw_two_folds']))
    assert not any(any(v) for v in reads.values())
    routes=[]
    allcharges=[]
    def collect(path,p):
        for n,g in enumerate(p['groups']):
            d=next(z for z in p['preflight'] if z['ids']==g['ids'])
            if g.get('blocker'):
                routes.append(dict(highest=g['highest'],mode=g['mode'],blocker=g['blocker']))
                continue
            rr=g['axes']
            assert [cell['functional'] for cell in rr]==[1,2]
            for j,z in enumerate(rr,1):
                if 'literal_dot_table'in z:
                    assert z['literal_branch']['compared_nonzero']
                    assert sha(path.with_name(path.stem+f'-band{n}-L{j}-dots.json'))==z['literal_dot_table']
                if 'charged'in z:allcharges.append(z['charged'])
            vals=rec(d,np.array([z['values'] for z in rr]).T)
            assert not reads.keys()&dict(vals).keys()
            for j,k in enumerate(dict(vals)):
                assert dict(vals)[k]==[cell['with_cache'][j] for cell in rr]
            reads.update(vals)
    collect(x.corrected,a)
    assert reads=={tuple(te['id']):te['quotient'] for te in a['tested']}
    collect(x.tail,b)
    assert reads=={tuple(te['id']):te['quotient'] for te in b['tested']}
    qry=np.array(list(reads.values()),dtype=np.int64).T
    r0=Q.B.minor(qry)['rank']+2
    ra=Q.B.minor(np.column_stack((qry,y)))['rank']+2
    assert r0==b['projected_rank'] and ra==b['augmented_rank']
    assert max(allcharges)<=Q.CAP
    completed={g['highest'] for g in b['groups'] if not g.get('blocker')}
    recovered=[s for s in routes if s['highest'] in completed]
    routes=[s for s in routes if s['highest'] not in completed]
    print(json.dumps(dict(schema='p05-d9-final-two-functional-offset-audit-v1',
                          main=sha(x.corrected),tail=sha(x.tail),prior=AUDIT,prime=P,target=y,
                          projected_rank=r0,augmented_rank=ra,total_quotient_columns=len(reads),
                          direct_41000=reads[D410],not_read=routes,recovered_routes=recovered,
                          largest_completed_charge=max(allcharges),
                          two_independent_functionals_verified=True,unchanged_old_crosses=400),
                     sort_keys=True,indent=2))


if __name__=='__main__':
    main()
