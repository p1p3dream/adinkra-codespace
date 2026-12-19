#!/usr/bin/env python3
"""Verify gauge Schur reads and target separator, without literal contractions."""
from pathlib import Path
import json
import sys
import numpy as np

from p05_full32_metric_d9_panel84_87_gauge_cache import A,AP,d9,P,Q,sha


def main(carry_path,batch_path):
    q=A.load(batch_path)
    c=A.load(carry_path)
    a=d9('panel84_87_resume_audit')
    assert q['parent']==AP==sha(a)
    rows=q['rows']
    assert rows==[84,85,86,87] and q['carry']==sha(carry_path)
    x=d9('panel84_87_grouped_resume')
    v=A.load(x)
    assert q['cross']==sha(x) and q['selected_cross_unchanged']
    W=np.column_stack((-np.array(v['prefix_eliminator'],dtype=np.int64),np.eye(4,dtype=np.int64)))%P
    assert not (W@np.vstack((c['corrected_kernel'],v['old_kernel_cross']))%P).any()
    z=np.array(q['target'],dtype=np.int64)
    assert z.tolist()==v['projected_target']==[38958,26910,20416,17995]
    old={tuple(k):a for k,a in c['raw_cache']}
    matched={}
    groups=[]
    for g in q['literal_groups']:
        ip=next(k for k in q['groups'] if k['frame']==g['frame'])
        assert ip['row84_projected_packet_rank']>0
        assert g['charged']<=Q.CAP and g['literal_control']['value']
        for b in g['reads']:
            k=tuple(b['id'])
            assert b['native_norm']*b['right']['norm_inverse']%P==1 and k not in matched
            assert [i for i,_ in b['new_cells']]==rows
            matched[k]=[x for _,x in b['new_cells']]
        groups.append(dict(frame=g['frame'],ids=g['ids'],row84_packet_rank=ip['row84_projected_packet_rank'],
                           charge=g['charged'],native_norms=[r['native_norm'] for r in g['reads']],
                           literal_control=g['literal_control']))
    base={tuple(k) for k in A.load(a)['tested_columns']}
    M=[]
    for g in q['projected_reads']:
        k=tuple(g['id'])
        assert k not in base and k not in map(tuple,c['selected_ids'])
        assert g['raw_new']==matched[k] and None not in old[k]
        p=W@np.array(old[k]+matched[k],dtype=np.int64)%P
        assert p.tolist()==g['projected']==[0]*4
        M.append(p)
    assert len(M)==5 and len(q['gains'])==0
    M=np.array(M,dtype=np.int64).T
    r0=Q.B.minor(M)['rank']
    r1=Q.B.minor(np.column_stack((M,z)))['rank']
    assert (r0,r1)==(q['projected_rank'],q['augmented_rank'])==(0,1)
    l=np.array(q['remaining_separator']['coefficients'],dtype=np.int64)
    assert not (l@M%P).any() and l@z%P==q['remaining_separator']['target']==38958
    print(json.dumps(dict(schema='p05-d9-panel84-87-distinct-gauge-audit-v1',prior=AP,
        batch_sha256=sha(batch_path),current_natural_unit84=52470,prime=P,rows=rows,
        selected_cross_cells_untouched=336,groups=groups,projected_reads=q['projected_reads'],
        projected_rank=r0,augmented_rank=r1,pivot_rows=[],pivot_ids=[],
        separator=q['remaining_separator'],scope='five new gauge columns only',no_promoted_prefix=True),
        indent=2,sort_keys=True))


if __name__=='__main__':
    main(Path(sys.argv[1]),Path(sys.argv[2]))
