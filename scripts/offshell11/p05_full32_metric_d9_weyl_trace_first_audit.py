#!/usr/bin/env python3
"""Independently verify raw trace-freeness and exact post-projector equality."""
from argparse import ArgumentParser
from itertools import groupby
from pathlib import Path
import gzip
import json
import math

from p05_full32_metric_d9_weyl_trace_first import A,DOC,P,Q,PRIOR,FOLDED,CURVATURE_CHECKPOINT,RAW101,sha,WeylFrame,Relations

SEED='11d48a4fb1443a9d75d8e6f31bbbd52cfa18ffd96ecf86f6ea82ae6c570fe792'


def payload(p):
    return json.loads(gzip.decompress(p.read_bytes()))


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('receipt',type=Path)
    a=p.parse_args().receipt
    x=A.load(a)
    assert not x.get('blocker') and x['reused_curvature_checkpoint']==CURVATURE_CHECKPOINT
    assert x['prior_fold']==PRIOR and x['payload']==FOLDED
    assert x['preserved_101']==RAW101 and x['preserved_selected_crosses']==400
    assert x['counted_moves']==9461589<=Q.CAP
    before=DOC/'p05_full32_metric_d9_genuine_weyl_normalizer_fold-20261204-folded.json.gz'
    source=DOC/'p05_full32_metric_d9_genuine_global_weyl_dual-20261204-seed.json.gz'
    after=a.with_name(a.stem+'-post-traces.json.gz')
    assert sha(before)==FOLDED and sha(source)==SEED and sha(after)==x['after_both_traces']['payload']
    data=payload(before)['folded']
    assert len(data)==88156 and data==payload(after)
    f=WeylFrame();T=Relations(f)
    polar=f.polar
    assert len(polar)==30
    t={}
    for j,c in polar.items():
        for k,v in f.curv_constraints[j].items():Q.B.push(t,k,c*v)
    assert not t
    prior=payload(source)
    assert len(prior)==285240
    shapes=set();slices=0
    i=min(polar)
    for (_,tr),items in groupby(prior,key=lambda z:(z[0][0],tuple(z[0][1][:4]))):
        rr={k[4]:v for (m,k),v in items}
        a0=rr[i]*pow(polar[i],-1,P)%P
        assert rr=={j:a0*c%P for j,c in polar.items()}
        shapes.add(tr[:3]);slices+=1
    assert len(shapes)==4 and slices==9508
    for k in shapes:
        assert not [a for a,v in T.trace((*k,0,0)).items() if a[0]==5]
    gam={tuple(k[:3]) for (_,k),v in data}
    assert len(gam)==64
    for k in gam:assert not [a for a,v in T.trace((*k,0,0)).items() if a[0]==5]
    c=x['curvature_projector'];g=x['gamma_projector'];b=x['curvature_stage'];d=x['gamma_stage']
    assert c['shape']==[451,1540] and c['rank_trace']==396 and c['checked_transported_duals']==451
    assert all(math.gcd(z,P)==1 for z in c['unit_denominators'])
    assert g['trace_shape']==[352,5984] and g['transported_duals_checked']==352
    assert Counter(g['gram_unit_determinants'])=={22813:16,42708:16}
    assert b['input_slices']==3092 and b['normalized_profiles']==11 and b['changed_slices']==537
    assert b['projected_support']==92532 and b['refolded_support']==88156 and b['same_refolded_vector']
    assert d['normalized_profiles']==64 and d['changed_slices']==0 and d['same_before_refold']
    assert x['control']['archived_nonzero_value']==33165 and x['control']['folded_support']==620
    assert x['control']['fixed_before_fold_by_both_projectors'] and not x['control']['physical_replay']
    print(json.dumps(dict(schema='p05-trace-first-fold-equality-audit-v1',receipt=sha(a),prime=P,
                          raw_curvature_slices=slices,raw_trace_free_curvature_profiles=1,
                          raw_gamma_triples_trace_free=len(shapes),folded_gamma_triples_trace_free=len(gam),
                          curvature_stage_support=[88156,92532,88156],
                          gamma_trace_stage_support=[88156,88156,88156],
                          exact_original_fold_equals_post_trace_fold=True,archived_control_nonzero=33165,
                          no_lorentz_diagonal_claim=True,no_new_closure=True,retained_101=RAW101,retained_crosses=400),
                     indent=2,sort_keys=True))


if __name__=='__main__':
    from collections import Counter
    main()
