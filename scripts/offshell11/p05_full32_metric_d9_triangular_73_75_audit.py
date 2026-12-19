#!/usr/bin/env python3
"""Verify the triangular minor with no substitute values for the old crosses."""
from argparse import ArgumentParser
from pathlib import Path
import json

import numpy as np
from p05_full32_metric_d9_triangular_73_75 import (
    A,J,N,P,Q,load_fixed,old,inputs_fixed,ROW72,ROW72AUDIT,ROWS,BASE,ENTRY,PIVOT)


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('ledger',type=Path)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    assert not a.out.exists()
    s=A.load(a.ledger)
    f,fa=old()
    _,b,m,_=load_fixed()
    r,ra=inputs_fixed()
    assert (s['parent72'],s['audit72'])==(ROW72,ROW72AUDIT)
    assert ra['unit']==55194 and tuple(r['gains'][0]['id'])==PIVOT
    assert r['gains'][0]['read']==ENTRY and s['pre_pivot_unit']==fa['subset_unit']==BASE
    assert s['original_31111_crosses']=='unknown and unused' and s['target_residual_not_inferred']
    G=np.asarray(m['carried_basis']['corrected_kernel_square'],dtype=np.int64)
    K=np.asarray(b['corrected_old_kernel_offblock'],dtype=np.int64)
    W0=np.column_stack((-(K@Q.T.inverse(G)%P),np.eye(4,dtype=np.int64)))%P
    assert W0.tolist()==f['reduced_functionals']
    assert f['projected_pivot_cols']==[[0],[0],[57847],[0]]
    W={j:W0[j-72] for j in ROWS}
    assert {str(j):w.tolist() for j,w in W.items()}==s['row_functionals']
    qrs={j:np.flatnonzero(w) for j,w in W.items()}
    arcs={tuple(k):v for k,v in b['raw_cache']}
    ground,ip,Tc,_=N.top_system()
    top=[ground[i] for i in ip]
    off={k:i for i,k in enumerate(ground)}
    def dot(k,j):
        v=arcs.get(k,{})
        w=W[j];use=qrs[j]
        if v and all(v[i] is not None for i in use):
            return int(w[use]@np.asarray([v[i] for i in use],dtype=np.int64)%P)
    missing=[i for i,k in enumerate(top) if any(dot(k,j) is None for j in ROWS)]
    assert s['missing_top_indices']==missing
    known={tuple(x['id']) for t in (b,f,r) for x in t['attempts']}
    known|=set(map(tuple,b['old_kernel_pivots']))|set(top)|{PIVOT}
    assert set(map(tuple,s['old_ids_barred']))==known
    events={}
    for q in s['events']:
        k=tuple(q['id']);j=q['row']
        assert (k,j) not in events and k not in known and k!=PIVOT
        d=q['proof']
        assert len(d['dual'])==1 and d['dual'][0]['peak']<=2_000_000 and d['combined_band_moves']<=Q.CAP
        if d['restored']:
            rr=d['restored']
            norm=rr.get('orthogonal_norm',rr.get('raw_norm',rr.get('norm')))
            assert pow(norm,-1,P)==d['right_norm_inverse']
        assert q['support']['surviving_packets_per_row'][0]>0
        events[k,j]=q
    columns=s['columns']
    values=[]
    for i,c in enumerate(columns):
        assert c['terms']==s['planned'][i]['terms']
        k0=[(tuple(k),u) for k,u in c['terms']]
        assert not any(k in known for k,u in k0)
        t=sum((u*Tc[:,off[k]] for k,u in k0 if len(k)<5),start=np.zeros(42,dtype=np.int64))%P
        assert not t[missing].any()
        if c['form']=='matched direct':
            i=top.index(tuple(c['missing_top_pivot_id']))
            q=Tc[i,off[k0[1][0]]]
            assert i in missing and q and q==c['missing_top_pivot']
            assert (Tc[i,off[k0[0][0]]]+k0[1][1]*q)%P==0
        v={}
        for j,w in c['values'].items():
            j=int(j)
            rs=[events[k,j]['raw'] for k,_ in k0]
            sp=c['details'][str(j)]
            assert sp['raw_values']==rs
            sub=[dict(id=list(top[i]),coefficient=int(t[i]),value=dot(top[i],j)) for i in np.flatnonzero(t)]
            assert sub==sp['top_correction']
            z=(sum(u*v for (_,u),v in zip(k0,rs,strict=True))-
               sum(z['coefficient']*z['value'] for z in sub))%P
            assert z==w
            v[j]=z
        values.append(v)
    for tag,c in s['certificates'].items():
        rows=list(map(int,tag.split(',')))
        assert rows==c['lower_rows'] and all(j in (73,75) for j in rows)
        cert=[]
        for col in c['selected']:
            terms=col['terms']
            assert sum(w*values[i][72] for i,w in terms)%P==0
            q=[sum(w*values[i][j] for i,w in terms)%P for j in rows]
            assert q==col['projection']
            if len(terms)>1:
                assert len(terms)==2 and terms[1][0]==c['eliminate72_candidate']
                assert values[terms[1][0]][72]%P
            cert.append(q)
        H=np.asarray(cert,dtype=np.int64).T
        lower=J.determinant(H,P)
        sign=(-1)**sum(j<74 for j in [72,*rows])
        assert lower and lower==c['lower_unit'] and H.tolist()==c['lower_square']
        assert c['appended_unit']==BASE*ENTRY*lower%P and c['natural_unit']==BASE*ENTRY*lower*sign%P
        assert c['row_sort_sign']==sign and c['unknown_pivot_crosses_unused']
        assert c['common_rows']==sorted([*range(73),74,*rows])
    out=dict(schema='p05-d9-triangular-73-75-audit-v1',ledger=N.W.digest(a.ledger),parent=ROW72,
             retained_natural_unit=55194,known_pivot_entry=ENTRY,raw_cells_checked=len(events),
             columns_verified=len(values),candidate_residues=values,certificates=s['certificates'],
             target_residual_not_inferred=True,both_original_crosses_unused=True,
             no_characteristic_zero_upper_bound=True,seconds=s['seconds'],rss_bytes=s['rss_bytes'])
    a.out.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    main()
