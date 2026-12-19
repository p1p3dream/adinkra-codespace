#!/usr/bin/env python3
"""Check fresh paired reads against corrected offsets and new literal controls."""
from argparse import ArgumentParser
from pathlib import Path
import json
import numpy as np

from p05_full32_metric_d9_final_normalized_dual import (
    A,DOC,P,Q,N,L,TAIL,SEALED_DUAL,CARRY101,context,sha,top_projection,verify_paired_literal,
)


def main():
    cli=ArgumentParser(description=__doc__)
    cli.add_argument('receipt',type=Path)
    cli.add_argument('plan',type=Path)
    cli.add_argument('previous',type=Path)
    x=cli.parse_args()
    a,b,p=A.load(x.receipt),A.load(x.plan),A.load(x.previous)
    assert sha(x.plan)==a['parent']==TAIL and sha(x.previous)==a['previous_dual']==SEALED_DUAL
    assert a['retained_raw_101']==CARRY101 and a['retained_unit_101']==4160
    assert a['all_pairs_zero'] and a['genuine_new_columns']==11 and a['untouched_selected_cells']==400
    c=DOC/'p05_full32_metric_d9_materialized_100_weyl_roster-20261203.json'
    _,_,rows,wr,tops,piv,raw,R,_,U,_,_,W,C,r=context(c,100)
    assert rows==a['rows'] and (L@r%P).tolist()==a['target']
    ti,_,tt,_=N.top_system()
    k0={tuple(v['id']) for v in b['tested']}|{tuple(v['id']) for v in p['screened_pairs']}
    out=[]
    for band in a['bands']:
        assert 'blocker' not in band
        h,m=band['selected_highest'],band['selected_mode']
        ids=list(map(tuple,band['selected_ids']))
        assert not set(ids)&k0
        k0.update(ids)
        base=next(d for d in b['preflight'] if d['ids']==band['selected_ids'])
        pre=next(d for d in a['preflights'] if d['ids']==band['selected_ids'])
        old=next(d for d in p['preflights'] if d['ids']==band['selected_ids'])
        assert pre['matches_priced_normalized_masks'] and pre['axes']==old['axes']
        assert pre['native_norms']==band['selected_norms']==old['native_norms'] and all(band['selected_norms'])
        # Direct uses the raw top image of tau. Full quadric gauge uses exact top zero.
        upper={k:U@tt[:,ti.index(k)]%P if m=='direct' else np.zeros(42,dtype=np.int64) for k in ids}
        cache={k:(raw.get(k,[])+[None]*len(wr))[:len(wr)] for k in ids}
        W0=L@W%P
        O=[]
        for j,k in enumerate(ids):
            a0=np.array([v or 0 for v in cache[k]])
            t=tt[:,ti.index(k)] if m=='direct' else np.zeros(42,dtype=np.int64)
            u=top_projection(C,U,W@R%P,t)
            assert np.array_equal(u,C@upper[k]%P)
            O.append((W0@a0-L@u)%P)
        assert np.asarray(O).tolist()==base['cached_part']
        read=band['read_axes']
        for j,z in enumerate(read,1):
            assert z['functional']==j and z['charged']<=Q.CAP
            assert z['literal_signed_branch']['compared_nonzero']
            assert sha(x.receipt.with_name(x.receipt.stem+f'-{h}-{m}-L{j}-dots.json'))==z['dot_table']
        X=np.array([z['pairing_raw'] for z in read],dtype=np.int64).T
        pair=(X+np.array(O))%P
        assert pair.tolist()==[d['value'] for d in band['screened_pairs']]==[[0,0]]*len(ids)
        witness,=band['literal_checked']
        k=tuple(witness['id'])
        assert k==ids[0]
        filled=cache[k][:]
        for t in band['literal_materialization']:
            i=wr.index(t['row'])
            assert filled[i] is None and list(map(tuple,t['ids']))==[k]
            filled[i],=t['values']
            if digest:=t.get('literal_dot_table'):
                assert sha(x.receipt.with_name(x.receipt.stem+f'-{h}-{m}-control-row{t["row"]}-dots.json'))==digest
        assert None not in filled
        V=verify_paired_literal(L,W,C,np.asarray(filled,dtype=np.int64),upper[k],pair[0])
        assert V.tolist()==witness['four_vector'] and np.any(V)
        out.append(dict(highest=h,mode=m,ids=ids,actual_pair=pair.tolist(),
                        raw_fold_values=X.tolist(),cache_plus_top_offsets=np.asarray(O).tolist(),
                        norm_units=band['selected_norms'],charged_axes=[z['charged'] for z in read],
                        literal_full_four=V.tolist(),literal_control_id=k))
    assert [z['mode'] for z in out]==['direct','full']
    assert a['projected_rank']==2 and a['augmented_rank']==3
    print(json.dumps(dict(schema='p05-final-dual-two-unread-bands-audit-v1',receipt=sha(x.receipt),
                          genuine_bands=out,retained_101=CARRY101,retained_unit_101=4160,
                          untouched_crosses=400,prime=P,projected_and_augmented=[2,3]),
                     sort_keys=True,indent=2))


if __name__=='__main__':
    main()
