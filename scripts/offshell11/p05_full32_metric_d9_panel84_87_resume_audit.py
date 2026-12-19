#!/usr/bin/env python3
"""Audit the preserved cells and projected residues without coefficient reads."""
import json
from pathlib import Path
import sys
import numpy as np

from p05_full32_metric_d9_panel83_grouped_cache import A,N,P,Q,J,sha,d9
from p05_full32_metric_d9_panel81_weyl_crosses import inputs


def main(f):
    names=('bootstrap','transposed_resume','grouped_resume','projected_cache','projected_cache_next')
    p=[d9('panel84_87_'+n) for n in names]
    start,rec,full,a,b=map(A.load,p)
    assert rec['resumed_from']==sha(p[0]) and full['resumed_from']==sha(p[1])
    assert a['parent']==b['parent']==sha(p[2]) and b['prior_projected_batch']==sha(p[3])
    carry=A.load(f)
    assert full['carry']==sha(f) and carry['natural_unit84']==52470
    assert carry['wave_substitution_exact_mod_prime'] and len(carry['verified_product'])==84
    def vs(q):return dict((tuple(k),v) for k,v in q['rows84_87_cache'])
    old,mid,new=map(vs,(start,rec,full))
    for x,y in ((old,mid),(mid,new)):
        for k,v in x.items():assert y[k]==v
    k=('two_form','31100',0,2,'full')
    assert k not in old and mid[k]==new[k]==rec['recovered_31100_raw']==[0,17211,49748,29683]
    assert [q['row'] for q in rec['missing_31100_recovery']]==list(range(84,88))
    assert [q['values'][0] for q in rec['missing_31100_recovery']]==mid[k]
    for q in rec['missing_31100_recovery']:
        if 'right_transpose' in q:assert q['right_transpose']['sampled_literal_right_coefficients']>=128
    nu=A.load(Q.DOC/'p05_full32_metric_b8_two_form_continue-20261203.json')
    s=next(b for b in nu['blocks'] if b['weight']=='31100')
    assert s['normalization']['unit_norms'][2]==46389
    assert len(old)==36 and len(mid)==37 and len(new)==84
    topo=list(map(tuple,carry['top_ids']));kp=list(map(tuple,carry['kernel_ids']))
    assert set(new)==set(topo+kp)
    T=np.array(carry['tau'],dtype=np.int64);G=np.array(carry['corrected_kernel'])
    R=np.array([new[k] for k in topo],dtype=np.int64).T
    H=np.array([new[k] for k in kp],dtype=np.int64).T
    K=(H-R@T)%P
    L=K@Q.T.inverse(G)%P
    assert np.array_equal(K,full['old_kernel_cross']) and np.array_equal(L,full['prefix_eliminator'])
    _,y=inputs()
    x=(R@np.array(carry['btop'])+H@np.array(carry['kernel_coefficients']))%P
    rr=(y[84:88]-x)%P
    assert rr.tolist()==a['target']==b['target']==full['projected_target']==[38958,26910,20416,17995]
    ids,ip,TC,_=N.top_system()
    oldraw={tuple(k):v for k,v in carry['raw_cache']}
    R0=np.array([oldraw[k] for k in topo],dtype=np.int64).T
    verified=[]
    park=[]
    seen=set()
    for z in a['attempts']+b['attempts']:
        k=tuple(z['id'])
        assert k not in seen
        seen.add(k)
        if 'projected' not in z:
            park.append(dict(id=k,reason=z['blocker']))
            continue
        u=np.array(z['top_terms'],dtype=np.int64)
        if len(k)<5:
            assert np.array_equal(u,TC[:,ids.index(k)])
        else:assert not u.any()
        zz=(np.array(z['raw_new'])-R@u-L@(np.array(oldraw[k])-R0@u))%P
        assert zz.tolist()==z['projected']==[0]*4
        verified.append(k)
    assert len(verified)==28 and len(park)==2
    print(json.dumps(dict(schema='p05-d9-panel84-87-resume-audit-v1',prime=P,carry=sha(f),natural_84_unit=52470,
        receipt_hashes=[(q.name,sha(q)) for q in p],preserved_committed_cells=144,
        recovered_31100=dict(id=('two_form','31100',0,2,'full'),order=[84,85,86,87],values=mid[('two_form','31100',0,2,'full')],
                             native_norm=46389,charges=[q['charged'] for q in rec['missing_31100_recovery']]),
        complete_old_cross_columns=84,complete_old_cross_cells=336,
        projected_target=rr.tolist(),old_witness_values=x.tolist(),
        tested_columns=verified,projected_rank=0,target_augmented_rank=1,scope='tested columns only',
        unmeasured_candidates=park,no_88_row_minor=True),sort_keys=True,indent=2))


if __name__=='__main__':
    main(Path(sys.argv[1]))
