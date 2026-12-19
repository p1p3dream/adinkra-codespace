#!/usr/bin/env python3
"""Audit the global Weyl pilot without repeating a contraction or closure."""
from argparse import ArgumentParser
from pathlib import Path
from itertools import combinations_with_replacement
import gzip
import json
import numpy as np

from p05_full32_metric_d9_global_weyl_dual import (
    A,DOC,P,Q,L,RAW,PRE,RAW101,WeylFrame,Relations,context,sha,weightE,weightR,top_projection,
)


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('receipt',type=Path)
    a=p.parse_args().receipt
    x=A.load(a)
    assert not x.get('blocker') and x['previous']==PRE and x['preserved_selected_crosses']==400
    c=DOC/'p05_full32_metric_d9_materialized_100_weyl_roster-20261203.json'
    _,y,_,wr,_,_,_,R,_,U,_,_,W,C,r=context(c,100)
    l=L[0]
    assert x['lower']==(l@W%P).tolist() and x['upper']==(-l@C%P).tolist()
    assert int(np.r_[x['upper'],x['lower']]@y%P)==l@r%P==51509
    n=DOC/'p05_full32_metric_d9_literal_101_substitution-20261204.json'
    assert sha(n)==RAW101 and A.load(n)['determinant_101']==4160
    q=DOC/'p05_full32_metric_d9_materialized_104_two_functionals-20261204.json'
    assert sha(q)==RAW
    z=next(t for t in A.load(q)['groups'] if t['highest']=='42200')
    c0={t['row']:t['values'][0] for t in z['entries']}
    xx=np.array([c0[i] for i in range(42)])
    vv=np.array([c0[i] for i in wr])
    t0=Q.T.inverse(U)@xx%P
    assert np.array_equal(U@t0%P,xx)
    assert l@top_projection(C,U,W@R%P,t0)%P==l@W@vv%P==16875
    assert x['control']['nonzero_folded_lower']==x['control']['nonzero_folded_top']==16875
    assert x['control']['raw_natural_row100']==33165 and x['control']['native_norm']==32948
    assert sum(x['control']['nonzero_opposite_relation_terms'])%P==0
    assert all(x['control']['nonzero_opposite_relation_terms'])
    f=WeylFrame()
    y0=Relations(f)
    seed=a.with_name(a.stem+'-seed.json.gz')
    assert sha(seed)==x['literal_seed']['raw_seed_payload']
    rr=json.loads(gzip.decompress(seed.read_bytes()))
    assert len(rr)==285240
    prev=None
    for (m,k),v in rr:
        key=(m,tuple(k))
        assert prev is None or prev<key
        assert 0<v<P and m.bit_count()==8 and len(k)==5 and sorted(k[:3])==k[:3]
        assert weightE(m)==weightR(f,k)
        prev=key
    # The observed seed already gives Bianchi and Ricci transpose
    # examples. Independently test gamma trace in the same raw Weyl
    # representation even though it was not encountered in the closure.
    gamma=[]
    for z0 in combinations_with_replacement(range(32),3):
        raw=(*z0,16,0)
        key,c=y0.br(raw)
        for tag,t in y0.trace(raw).items():
            if tag[0]!=5:continue
            lhs=y0.tcol(tag,weightR(f,key)).get(key,0)
            assert lhs==t*pow(c,-1,P)%P
            gamma.append(dict(raw=raw,dual=key,tag=tag,value=lhs))
            if len(gamma)==12:break
        if len(gamma)==12:break
    assert len(gamma)==12
    F=x['closure']
    assert F['known_weight_zero_rows']==F['processed_rows']+F['still_queued']
    assert F['known_weight_zero_rows']==x['literal_seed']['assembled_weight_zero_entries']+F['newly_exposed_rows']
    assert F['observed_relation_columns']==F['incoming_root_columns']+sum(F['incoming_trace_columns'].values())
    assert F['known_weight_zero_rows']+F['observed_relation_columns']==2000019>x['tensor_live_cap']
    assert F['charge']<x['cap'] and not F['support_closed'] and not F['full_relation_identity_checked']
    print(json.dumps(dict(schema='p05-d9-global-weyl-dual-l1-audit-v1',receipt=sha(a),prime=P,
                          source_weight_zero_entries=len(rr),archived_nonzero_control=[33165,16875],
                          gamma_dual_controls=gamma,exposed_incidence_entries=2000019,
                          closure_attempt_only=True,no_global_annihilator_or_genuine_gain=True,
                          corrected_functional_on_target=51509,preserved_raw_101=RAW101,
                          preserved_selected_crosses=400),indent=2,sort_keys=True))


if __name__=='__main__':
    main()
