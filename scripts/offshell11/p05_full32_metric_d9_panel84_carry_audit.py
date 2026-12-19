#!/usr/bin/env python3
"""Independent literal 84-row arithmetic check, no coefficient evaluator."""
import json
from pathlib import Path
import sys
import numpy as np

from p05_full32_metric_d9_panel81_weyl_crosses import A,P,J,Q,inputs,load
from p05_full32_metric_d9_panel83_grouped_cache import d9,sha
from p05_full32_metric_d9_panel84_weyl_carry import D1,OLD,FULL,TAIL


def main(f):
    q=A.load(f)
    assert q['full_native_carry_materialized'] and q['tail']==TAIL
    s=d9('panel83_weyl_direct_tail')
    assert sha(s)==TAIL
    st=A.load(s)
    z=(st['copy1']['s1']-7797-28085*st['m'])%P
    assert z==40911 and 62750*z%P==52470 and 7187*z%P==34630
    raw={tuple(k):v for k,v in q['raw_cache']}
    im=list(map(tuple,q['top_ids']))
    jm=list(map(tuple,q['kernel_ids']))
    assert len(im)==len(jm)==42 and jm[-3:]==FULL+[D1]
    _,_,_,w,r,_,p,G,K,_=load()
    e=np.array(A.load(d9('panel83_weyl41000_direct'))['lower_weights'],dtype=np.int64)
    assert [int(e@raw[k]%P) for k in (OLD,D1)]==[45837,24245]
    U=np.array(q['top_matrix'],dtype=np.int64)
    S=np.array(q['tau'],dtype=np.int64)
    R=np.array([raw[k] for k in im],dtype=np.int64).T
    L=np.array([raw[k] for k in jm],dtype=np.int64).T
    H=(L-R@S)%P
    C=np.block([[U,U@S%P],[R,L]])
    coeff=np.array(q['btop']+q['kernel_coefficients'],dtype=np.int64)
    _,y=inputs()
    assert (C@coeff%P).tolist()==q['verified_product']==y[:84].tolist()
    assert J.determinant(U,P)==8949 and J.determinant(C,P)==52470
    assert np.array_equal(H[:,:39],K) and H.tolist()==q['corrected_kernel']
    assert ((w@H[:,39:41])%P).tolist()==[[15953,16605],[22165,9501],[54839,21539]]
    assert int(e@H[:,-1]%P)==40911
    assert int(coeff[-1])==7187 and q['selected_ids']==q['top_ids']+q['kernel_ids']
    d=q['reads']['41000_both_full_lower']['completed']
    assert [t['row'] for t in d]==list(range(42,81))
    for t in d:
        a=t['axis']
        i=t['row']
        assert a['values']==[raw[k][i-42] for k in FULL]
        if 'literal_dot_table' in a:
            fp=f.with_name(f.stem+f'-row{i}-dots.json')
            assert sha(fp)==a['literal_dot_table']
    print(json.dumps(dict(schema='p05-d9-literal-carry84-audit-v1',carry=sha(f),direct_tail=TAIL,
            bound_rows=list(range(84)),selected_ids=q['selected_ids'],prime=P,
            literal_natural84_determinant=52470,full_target_substitution=True,m=45837,s1=24245,z=40911,
            literal_carry_coefficient_7187=True,last_three_coefficients=coeff[-3:].tolist(),
            largest_charged_q0h_literal=max(t['axis']['charged'] for t in d),
            total_disjoint_q0h_moves=sum(t['axis']['charged'] for t in d),
            independent_lower_folds_verified=True),sort_keys=True,indent=2))


if __name__=='__main__':
    main(Path(sys.argv[1]))
