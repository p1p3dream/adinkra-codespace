#!/usr/bin/env python3
"""Arithmetic check for the one newly restricted normalized dual band."""
from argparse import ArgumentParser
from pathlib import Path
import json
import numpy as np

from p05_full32_metric_d9_final_normalized_dual import A,DOC,P,Q,N,L,TAIL,context,sha,verify_paired_literal


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('receipt',type=Path)
    x=ap.parse_args().receipt
    a=A.load(x)
    assert not a.get('blocker') and a['parent']==TAIL and a['untouched_selected_cells']==400
    c=DOC/'p05_full32_metric_d9_materialized_100_weyl_roster-20261203.json'
    _,_,rows,wr,top,old,raw,R,E,U,T,_,W,C,r=context(c,100)
    assert (L@r%P).tolist()==a['target']==[51509,25820]
    assert a['carry']==sha(c) and a['rows']==rows
    assert np.array_equal(C@U%P,W@R%P)
    assert a['lower_functionals']==(L@W%P).tolist() and a['top_functionals']==(-L@C%P).tolist()
    ti,i,T0,_=N.top_system()
    assert [ti[j] for j in i]==top
    K=list(map(tuple,a['selected_ids']))
    assert K==[('two_form','32111',0,j) for j in range(6)]
    assert a['selected_norms']==[53353,53278,61636,3644,39818,2291]
    Z=[]
    for axis,d in enumerate(a['read_axes'],1):
        assert d['functional']==axis and d['literal_signed_branch']['compared_nonzero']
        assert d['charged']<=Q.CAP and d['matched_native_norms']==a['selected_norms']
        assert sha(x.with_name(x.stem+f'-L{axis}-dots.json'))==d['dot_table']
        Z.append(d['pairing_raw'])
    M=np.array(Z,dtype=np.int64).T
    hi={k:U@T0[:,ti.index(k)]%P for k in K}
    off=np.array([((L@W%P)@np.array([v or 0 for v in (raw.get(k,[])+[None]*len(wr))[:len(wr)]])
                 -L@(C@hi[k]%P))%P for k in K])
    Qs=(M+off)%P
    assert Qs.tolist()==[q['value'] for q in a['screened_pairs']]==[[0,0]]*len(K)
    col={}
    for z in a['literal_materialization']:
        assert list(map(tuple,z['ids']))==[K[0]] and z['row'] not in col
        col[z['row']]=z['values'][0]
        if d0:=z.get('literal_dot_table'):
            assert d0==sha(x.with_name(x.stem+f'-control-row{z["row"]}-dots.json'))
    assert set(col)==set(wr)
    s=np.array([col[j] for j in wr])
    v=verify_paired_literal(L,W,C,s,hi[K[0]],[0,0])
    assert v.tolist()==a['literal_checked'][0]['four_vector']==[0,0,63583,0]
    assert a['projected_rank']==2 and a['augmented_rank']==3
    print(json.dumps(dict(schema='p05-d9-normalized-dual-slice-audit-v1',receipt=sha(x),prime=P,
                          ids=K,normalized_units=a['selected_norms'],raw_fold_values=M.tolist(),offsets=off.tolist(),
                          paired=Qs.tolist(),one_full_literal_schur_column=v.tolist(),
                          full_literal_id=K[0],whole_chart_fit=False,ranks=[2,3],new_paired_band_size=len(K),
                          preserved_crosses=400),indent=2,sort_keys=True))


if __name__=='__main__':
    main()
