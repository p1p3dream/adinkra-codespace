#!/usr/bin/env python3
"""Audit the completed raw reads that caught the 21111 offset error."""
from argparse import ArgumentParser
from pathlib import Path
import json
import numpy as np

from p05_full32_metric_d9_panel104_literal import A, DOC, P, J, N, L, IDS, TWO, AUDIT, CROSS100, CARRY100, context, d9, sha


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('literal',type=Path)
    ap.add_argument('projected',type=Path)
    a=ap.parse_args()
    x,q=A.load(a.literal),A.load(a.projected)
    assert x['prior']==CARRY100 and x['cross']==CROSS100 and x['old_projected_audit']==AUDIT
    assert x['two_functionals']==sha(a.projected)==TWO and not x['verified']
    c=DOC/'p05_full32_metric_d9_materialized_100_weyl_roster-20261203.json'
    _,_,rows,wr,tops,piv,raw,R,E,U,T,_,W,C,r=context(c,100)
    ids,_,tau,ts=N.top_system()
    assert x['archived_top_bank']==ts and np.array_equal(C@U%P,W@R%P)
    new={}
    saved=0
    valid=0
    for g in x['groups']:
        for k in map(tuple,g['ids']):
            new[k]={i:z for i,z in enumerate((U@tau[:,ids.index(k)]%P).tolist())} if k[0]!='weyl' else {}
        for i,k,z in g['archived_lower_cells']:
            k=tuple(k)
            assert i not in new[k] and raw[k][i-42]==z
            new[k][i]=z
            saved+=1
        for t in g['entries']:
            i=t['row']
            if 'literal_dot_table' in t:
                f=a.literal.with_name(a.literal.stem+f'-{g["highest"]}-row{i}-dots.json')
                assert t['literal_branch']['compared_nonzero'] and sha(f)==t['literal_dot_table']
            for k,z in zip(t['ids'],t['values'],strict=True):
                assert i not in new[tuple(k)]
                new[tuple(k)][i]=z
                valid+=1
    assert set(new)==set(IDS) and all(set(new[k])==set(range(104)) for k in IDS)
    M=np.array([[new[k][i] for i in range(104)] for k in IDS],dtype=np.int64).T
    X,D=M[:42],M[42:]
    V=W@D%P-C@X%P
    V%=P
    assert V[:,2:].tolist()==[[0,0]]*4
    prior=A.load(d9('panel100_103_weyl_roster_audit'))
    vv=np.array([d['vector'] for d in prior['tested'] if tuple(d['id']) in IDS]).T
    assert np.array_equal(V[:,:2],vv)
    g=q['groups'][0]
    p=next(p for p in q['preflight'] if p['ids']==g['ids'])
    found=[]
    for j,k in enumerate(g['ids']):
        k=tuple(k)
        assert len(raw[k][:42])==42 and all(v is not None for v in raw[k][:42])
        top=tau[:,ids.index(k)]
        fold=np.array([u['values'][j] for u in g['axes']])
        cached=(L@W%P)[:,:42]@np.array(raw[k][:42])%P
        bad=(cached-L@(C@top%P))%P
        right=(cached-L@(C@(U@top%P)%P))%P
        assert bad.tolist()==p['cached_part'][j]
        actual=(fold+right)%P
        assert not actual.any()
        if k in IDS[2:]:
            for i,miss in enumerate(p['missing']):
                assert int((L@W%P)[i,miss]@D[miss,IDS.index(k)]%P)==fold[i]
        found.append(dict(id=k,fold=fold.tolist(),old_offset=bad.tolist(),corrected_offset=right.tolist(),
                          corrected=actual.tolist(),superseded=((fold+bad)%P).tolist()))
    assert valid+saved+84==4*104
    base=np.block([[U,U@T%P],[R,E]])
    assert J.determinant(base[:100],P)==5055
    assert not J.determinant(np.column_stack((base,M)),P)
    print(json.dumps(dict(schema='p05-d9-literal-check-of-superseded-offset-v1',
                          old_receipt=sha(a.projected),literal_read=sha(a.literal),prime=P,
                          old_cross=CROSS100,carry=CARRY100,verified_fresh_raw_entries=valid,
                          archived_raw_lower_cells=saved,witness_104=False,
                          inherited_natural100_unit=5055,natural_104_for_these_ids=0,
                          true_schur_matrix=V.tolist(),corrected_21111=found,rows=rows,
                          two_weyl_independent_literal_vectors_verified=True,
                          residual_in_two_functionals=(L@r%P).tolist()),
                     sort_keys=True,indent=2))


if __name__=='__main__':
    main()
