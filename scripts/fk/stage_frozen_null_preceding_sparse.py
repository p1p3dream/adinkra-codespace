#!/usr/bin/env python3
"""Stream sparse exact radical matrices for a frozen ordinary curvature grade."""
import argparse
import hashlib
from itertools import combinations
import json
from math import comb
from pathlib import Path
import struct

import numpy as np

from check_frozen_flat_a3_injectivity import axpy
from check_frozen_g27_matter_radical_packets import radical_A3,row_tag
from check_frozen_g27_metric_triangular import tag_combinations
from check_frozen_g29_metric_triangular import metric_head
from check_frozen_null_socle_source_preimage import PLAN_SHA,get_chart
from check_frozen_null_source_high_grades import FORMS,TRANS,metric_weights,exact_weighted_support
from probe_frozen_null_next_frame_hook import exact_raw_metric_columns
from run_g27_cartan_stonkbot import publish
from verify_descendant_prolongation_certificate import sha


def packed_banks(head,tail,tags,missing,k0,k1,p):
    Pin=tag_combinations(missing)
    low=tag_combinations(missing-k0) if head else ()
    high=tag_combinations(missing-k1) if tail else ()
    banks=[(i,t,tag^w,terms) for rows,buckets,i in ((head,low,0),(tail,high,1))
           for terms in rows for tag in (row_tag(terms,tags),) for t,w in buckets]
    for t in range(16):
        cs=[(j,w) for j,tag in enumerate(tags) for w,q in Pin if t==tag^q]
        ci={v:i for i,v in enumerate(cs)}
        keep=[(i,missing,z) for i,missing,q,z in banks if q==t]
        m,n=len(keep),len(cs)
        e0=sum(i==0 for i,_,_ in keep)
        if not m:continue
        entries=[]
        for i,(_,r,z) in enumerate(keep):
            for (h,rd),c in z.items():
                if not rd&r:
                    u=ci[h,rd|r]
                    rr=rd; parity=0
                    while rr:
                        bit=rr&-rr;j=bit.bit_length()-1
                        parity^=(j-(r&(bit-1)).bit_count())&1
                        rr^=bit
                    val=(c*(-1)**parity)%p
                    if val:entries.append(((u*m+i)<<16)|val)
        E=np.asarray(entries,dtype='<u8')
        E.sort()
        assert np.all((E[1:]>>16)>(E[:-1]>>16))
        yield t,e0,m,n,E


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for k in ('results','stage','manifest'):ap.add_argument(k,type=Path)
    ap.add_argument('--grade',type=int,choices=(23,25,27),required=True)
    ap.add_argument('--prime',type=int,choices=(257,),default=257)
    ap.add_argument('--high-matter',action='store_true')
    args=ap.parse_args()
    root=args.results/'physical-fk-pure-primitive-source-20261119'
    fs={'clifford':root/'null-clifford-section-complete-fixture.json',
        'metric':root/'null-metric-clifford-fixture.json',
        'A3_plan':root/'strict-A3-formal-plan.bin'}
    cl,metric=(json.loads(fs[k].read_bytes()) for k in ('clifford','metric'))
    wire=fs['A3_plan'].read_bytes()
    assert sha(fs['A3_plan'])==PLAN_SHA
    all_inputs={k:sha(v) for k,v in fs.items()}
    bank=list(exact_raw_metric_columns(cl,metric))
    index={tuple(l):i for i,l in enumerate(metric['h_component_labels'])}
    args.stage.mkdir(parents=True,exist_ok=True)
    data=[]
    boosts=(3,) if args.high_matter else (-3,-1,1)
    for v in boosts:
        H=metric_head(cl,bank,v)
        exact_weighted_support(metric_weights(H,metric),v+1)
        h=lambda i,j:H.get(index[i,j],{})
        if v==-3:
            rows=[axpy(axpy(dict(h(0,0)),h(0,1),-2),h(1,1))]
        elif v==-1:
            rows=[axpy(dict(h(0,j)),h(1,j),-1) for j in TRANS]
        elif v==1:
            rows=[h(i,j) for i,j in FORMS]
        else:
            rows=[]
        head=[{(i,r>>16):v for (i,r),v in x.items()} for x in rows]
        tags=[t&15 for t,_ in get_chart(cl,v)]
        k=16-(args.grade-v)//2
        if v==1:
            A=radical_A3(cl,wire,get_chart(cl,v))
            assert all(m&3 in (1,2) for m in A)
            tail=[axpy(dict(A.get((1<<j)|(1<<l)|2,{})),
                      A.get((1<<j)|(1<<l)|1,{}),-1) for j,l in combinations(TRANS,2)]
            assert len(tail)==36 and all(tail)
        elif v==3:
            A=radical_A3(cl,wire,get_chart(cl,v))
            assert len(A)==93 and all(m&3 in (0,3) for m in A)
            tail=list(A.values())
        else:tail=[]
        record=[]
        for t,m0,m,n,E in packed_banks(head,tail,tags,k,1,3,args.prime):
            tname=(v,t,args.grade,0)
            path=args.stage/('w-'+'_'.join(map(str,tname))+'.coo')
            with path.open('wb') as f:
                f.write(struct.pack('<8sQ',b'FKRCOO01',len(E))); E.tofile(f)
            row={'doubled_weight':tname,'orbit':1,'target_rows':m,'projection_rows':m,
                 'source_columns':n,'boost':v,'wire_format':'FKRCOO01','nonzero':len(E),'wire_bytes':path.stat().st_size,
                 'formal_metric_rows':m0,'formal_matter_rows':m-m0,'rank_lower_bound':None,
                 'residue_matrix_sha256':hashlib.sha256(path.read_bytes()).hexdigest()}
            data.append(row);record.append(row)
            publish(args.manifest,{'schema':'11d-frozen-null-preceding-sparse-banks-v1','prime':args.prime,
                   'grade':args.grade,'inputs':all_inputs,
                   'high_matter_only':args.high_matter,'blocks':data})
        assert sum(x['formal_metric_rows'] for x in record)==len(head)*comb(16,k-1)
        assert sum(x['formal_matter_rows'] for x in record)==(len(tail)*comb(16,k-3) if tail else 0)
        print(v,k,len(record),'formal rows',sum(x['target_rows'] for x in record),
              'sparse bytes',sum(x['wire_bytes'] for x in record),flush=True)


if __name__=='__main__':
    main()
