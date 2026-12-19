#!/usr/bin/env python3
"""Stage exact three-packet ordinary metric rank tests at odd null source grades."""
import argparse
import hashlib
from itertools import combinations
import json
from math import comb
from pathlib import Path

import numpy as np

from check_frozen_flat_a3_injectivity import axpy
from check_frozen_g27_metric_triangular import blocks
from check_frozen_g27_matter_radical_packets import prepare_banks, radical_A3
from check_frozen_g29_metric_triangular import metric_head
from check_frozen_null_socle_source_preimage import PLAN_SHA, get_chart
from check_frozen_null_source_high_grades import FORMS, TRANS, exact_weighted_support, metric_weights
from probe_frozen_null_next_frame_hook import exact_raw_metric_columns
from run_g27_cartan_stonkbot import publish
from verify_descendant_prolongation_certificate import sha


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for k in ('results','stage','manifest'):
        ap.add_argument(k,type=Path)
    ap.add_argument('--grade',type=int,choices=(25,27),required=True)
    ap.add_argument('--prime',type=int,choices=(257,509),default=257)
    mode=ap.add_mutually_exclusive_group()
    mode.add_argument('--transverse-and-top-matter',action='store_true')
    mode.add_argument('--high-matter',action='store_true')
    args=ap.parse_args()
    root=args.results/'physical-fk-pure-primitive-source-20261119'
    fs={'clifford':root/'null-clifford-section-complete-fixture.json','metric':root/'null-metric-clifford-fixture.json'}
    cl,metric=(json.loads(f.read_bytes()) for f in fs.values())
    bank=list(exact_raw_metric_columns(cl,metric))
    ix={tuple(t):i for i,t in enumerate(metric['h_component_labels'])}
    args.stage.mkdir(parents=True,exist_ok=True)
    pub=[]
    if args.high_matter:
        packet_plan=((3,0),)
    elif args.transverse_and_top_matter:
        packet_plan=((1,45),)
    else:
        packet_plan=((-3,1),(-1,9),(1,45))
    for v,expected_component_dim in packet_plan:
        # D consumes an omitted radical, taking k missing slots to k-1.
        k=16-(args.grade-v)//2
        H=metric_head(cl,bank,v)
        exact_weighted_support(metric_weights(H,metric),v+1)
        h=lambda i,j:H.get(ix[i,j],{})
        if v==-3:
            rows=[axpy(axpy(dict(h(0,0)),h(0,1),-2),h(1,1))]
        elif v==-1:
            rows=[axpy(dict(h(0,j)),h(1,j),-1) for j in TRANS]
        elif v==1:
            rows=[h(i,j) for i,j in FORMS]
        else:
            rows=[]
        assert len(rows)==expected_component_dim
        tags=[t&15 for t,_ in get_chart(cl,v)]
        solve=blocks(rows,tags,k)
        extra=0
        if args.transverse_and_top_matter:
            fs['A3_plan']=root/'strict-A3-formal-plan.bin'
            assert sha(fs['A3_plan'])==PLAN_SHA
            A=radical_A3(cl,fs['A3_plan'].read_bytes(),get_chart(cl,1))
            assert all(m&3 in (1,2) for m in A)
            N=[]
            for j,l in combinations(TRANS,2):
                mask=(1<<j)|(1<<l)
                N.append(axpy(dict(A.get(mask|2,{})),A.get(mask|1,{}),-1))
            assert all(N)
            head=[{(h,q>>16):c for (h,q),c in x.items()} for x in rows]
            solve=((b,M) for b,_,M in prepare_banks(head,N,tags,k,1,3))
            extra=36*comb(16,k-3)
        elif args.high_matter:
            fs['A3_plan']=root/'strict-A3-formal-plan.bin'
            assert sha(fs['A3_plan'])==PLAN_SHA
            A=radical_A3(cl,fs['A3_plan'].read_bytes(),get_chart(cl,3))
            assert len(A)==93 and all(m&3 in (0,3) for m in A)
            solve=((b,M) for b,_,M in prepare_banks([],list(A.values()),tags,k,1,3))
            extra=93*comb(16,k-3)
        local=[]
        for b,M in solve:
            if not M.shape[0]:
                continue
            A=np.asarray(M%args.prime,dtype='<u2')
            w=(v,b,args.grade,0)
            name='w-'+'_'.join(map(str,w))+'.npy'
            np.save(args.stage/name,A,allow_pickle=False)
            local.append({'doubled_weight':w,'orbit':1,'boost':v,'source_grade':args.grade,
                          'source_missing_radicals':k,'source_columns':A.shape[1],
                          'projection_rows':A.shape[0],'target_rows':A.shape[0],
                          'rank_lower_bound':None,'residue_dtype':'uint16',
                          'residue_matrix_sha256':hashlib.sha256(memoryview(A)).hexdigest()})
        assert sum(r['target_rows'] for r in local)==expected_component_dim*comb(16,k-1)+extra
        print(v,k,len(local),sum(q['target_rows'] for q in local),flush=True)
        pub.extend(local)
        publish(args.manifest,{'schema':'11d-frozen-null-metric-triangular-to-device-v1',
                              'prime':args.prime,'source_total_grade':args.grade,
                              'top_matter_rows':extra,
                              'inputs':{k:sha(f) for k,f in fs.items()},'blocks':pub})


if __name__=='__main__':
    main()
