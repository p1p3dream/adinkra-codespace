#!/usr/bin/env python3
"""Rank the full ordinary metric quotient at frozen null grade 27."""
import argparse
from collections import defaultdict
from ctypes import CDLL,c_void_p,c_long,c_ulong
from functools import reduce
import hashlib
from itertools import combinations
import json
from operator import xor
from pathlib import Path

import numpy as np

from check_frozen_flat_a3_injectivity import axpy
from check_frozen_g29_metric_triangular import metric_head
from check_frozen_null_socle_source_preimage import get_chart
from check_frozen_null_source_high_grades import TRANS,FORMS
from probe_frozen_null_next_frame_hook import exact_raw_metric_columns
from verify_descendant_prolongation_certificate import sha


def tag_combinations(k):
    return [((sum(1<<i for i in q)),reduce(xor,q,0))
            for q in combinations(range(16),k)]


def blocks(rows,tags,k):
    pin=tag_combinations(k)
    pout=tag_combinations(k-1)
    formal=[]
    for q in rows:
        bank={}
        for (j,w),v in q.items():
            assert w.bit_count()==1 and w>>16
            bank[j,w.bit_length()-17]=v
        gt,={tags[j]^r for j,r in bank}
        formal.append((gt,bank))
    for b in range(16):
        cs=[(j,w) for j,t in enumerate(tags) for w,a in pin if t^a==b]
        ix={k:c for c,k in enumerate(cs)}
        rs=[(i,w) for i,(t,_) in enumerate(formal) for w,a in pout if t^a==b]
        m=np.zeros((len(rs),len(cs)),dtype=np.int32)
        for i,(q,w) in enumerate(rs):
            for (h,r),v in formal[q][1].items():
                bit=1<<r
                if w&bit:
                    continue
                src=w|bit
                c=ix[h,src]
                sign=(-1)**(r-(w&(bit-1)).bit_count())
                assert not m[i,c]
                m[i,c]=sign*v
        yield b,m


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for k in ('results','library','output'):
        ap.add_argument(k,type=Path)
    a=ap.parse_args()
    mt=a.results/'physical-fk-pure-primitive-source-20261119'
    paths={'clifford':mt/'null-clifford-section-complete-fixture.json',
           'metric':mt/'null-metric-clifford-fixture.json'}
    cl,metric=(json.loads(paths[k].read_bytes()) for k in ('clifford','metric'))
    bn=list(exact_raw_metric_columns(cl,metric))
    ix={tuple(p):i for i,p in enumerate(metric['h_component_labels'])}
    rk=CDLL(str(a.library)).frozen_socle_rank
    rk.argtypes=[c_void_p,c_long,c_long,c_ulong];rk.restype=c_long
    results={}
    for boost,k in ((-3,1),(-1,2),(1,3)):
        H=metric_head(cl,bn,boost)
        rows=[]
        h=lambda i,j:H.get(ix[i,j],{})
        if boost==-3:
            rows=[axpy(axpy(dict(h(0,0)),h(0,1),-2),h(1,1))]
        elif boost==-1:
            rows=[axpy(dict(h(0,j)),h(1,j),-1) for j in TRANS]
        else:
            rows=[h(i,j) for i,j in FORMS]
        tags=[t&15 for t,_ in get_chart(cl,boost)]
        cells=[]
        for b,m in blocks(rows,tags,k):
            nr,nc=m.shape
            rank=[rk(m.ctypes.data,nr,nc,p) if nr else 0 for p in (65537,131071)]
            assert rank[0]==rank[1]
            cells.append({'xor':b,'rows':nr,'cols':nc,'rank':rank,
                          'matrix_sha256':hashlib.sha256(m.astype('<i4').tobytes()).hexdigest()})
        R=sum(x['rank'][0] for x in cells)
        n=sum(x['rows'] for x in cells)
        print(boost,'rank',R,'rows',n,flush=True)
        results[str(boost)]={'rank_lower_bound':R,'rows':n,'full_row_rank_verified':R==n,'blocks':cells}
    r=sum(v['rank_lower_bound'] for v in results.values())
    full=all(v['full_row_rank_verified'] for v in results.values())
    out={'schema':'11d-frozen-null-grade27-metric-curvature-rank-v1',
         'inputs':{k:sha(v) for k,v in paths.items()},'triangular_blocks':results,
         'actual_ordinary_metric_curvature_rank_lower_bound':r*256,'exact_rank':full}
    # Pure metric corrections at successive weights give a triangular
    # argument: each specified H boost can change only its row and earlier
    # lower-radical metric weights, since the metric is first order.
    if full:
        assert r==1+9*16+45*120
    a.output.write_text(json.dumps(out,indent=2)+'\n')
    print("metric",r*256,"exact",full,flush=True)


if __name__=='__main__':
    main()
