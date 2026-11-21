#!/usr/bin/env python3
"""Audit the three highest full frozen-source grades, including radical mixing."""
import argparse
from collections import defaultdict
from ctypes import CDLL,c_void_p,c_long,c_ulong
from functools import lru_cache
from itertools import combinations,combinations_with_replacement
import json
from math import comb
from pathlib import Path
import struct

import numpy as np

from check_frozen_flat_a3_injectivity import accum,axpy
from check_frozen_null_socle_source_preimage import F,PLAN_SHA,canonical,templates
from verify_descendant_prolongation_certificate import sha
from verify_frozen_physical_A3_socle_head import gamma_word

TRANS=tuple(range(2,11))
PAIRS=tuple(combinations(TRANS,2))
FORMS=[(i,j) for i,j in combinations_with_replacement(TRANS,2)]


def metric_weights(rows,metric):
    index={tuple(x):i for i,x in enumerate(metric["h_component_labels"])}
    h=lambda a,b:rows.get(index[a,b],{})
    out=defaultdict(list)
    for s,r in (
        (4,axpy(axpy(dict(h(0,0)),h(0,1),2),h(1,1))),
        (-4,axpy(axpy(dict(h(0,0)),h(0,1),-2),h(1,1))),
        (0,axpy(dict(h(0,0)),h(1,1),-1)),
    ):
        out[s].append(r)
    for j in TRANS:
        out[2].append(axpy(dict(h(0,j)),h(1,j)))
        out[-2].append(axpy(dict(h(0,j)),h(1,j),-1))
        for k in range(j,11):
            out[0].append(h(j,k))
    return out


def A_weights(A):
    out={w:[] for w in (-2,0,2)}
    for m in F:
        if m&3 in (0,3):
            out[0].append(A.get(m,{}))
        if m&3==2:
            a=A.get(m,{})
            b=A.get(m^3,{})
            out[2].append(axpy(dict(a),b))
            out[-2].append(axpy(dict(a),b,-1))
    return out


def exact_weighted_support(ops,boost):
    cells=0
    for w,rs in ops.items():
        for r in rs:
            for (_,d),c in r.items():
                assert c
                assert w==boost-2*(d>>16).bit_count(),(boost,w,d,c)
                cells+=1
    return cells


def scalar_templates(cl,wire):
    ci=cl["C_inverse_columns"]
    g=cl["gamma_columns"]
    @lru_cache(None)
    def G(mask,s):
        d,c=ci[s]
        t,z=gamma_word(g,tuple(a for a in range(11) if mask>>a&1),d)
        return t,-c*z*(-1 if mask&1 else 1)
    out=defaultdict(dict)
    for m,kind,k,l,v,axis,c in struct.iter_unpack("<7i",wire[12:]):
        if kind!=2:
            continue
        for s in range(32):
            d,cd=G(k,s)
            if d==s and s>=16:
                continue
            word,sign=canonical((d,s))
            accum(out[m],(0,word),11*c*cd*sign)
    return out


def formal_metric_matrix(op,metric):
    ix={tuple(x):i for i,x in enumerate(metric["h_component_labels"])}
    mat=np.zeros((45,144*16),dtype=np.int32)
    for i,key in enumerate(FORMS):
        for (h,w),z in op.get(ix[key],{}).items():
            assert w.bit_count()==1 and w>>16
            mat[i,h*16+(w.bit_length()-1-16)]=z
    return mat


def formal_A3_matrix(op):
    mat=np.zeros((36*16,16*120),dtype=np.int32)
    rad={((1<<a)|(1<<b)):i for i,(a,b) in enumerate(combinations(range(16),2))}
    for i,(a,b) in enumerate(PAIRS):
        key=(1<<a)|(1<<b)|2
        for (h,w),z in op.get(key,{}).items():
            r=w>>16
            q=w&65535
            assert q.bit_count()==1 and r.bit_count()==2
            col=h*120+rad[r]
            k=q.bit_length()-1
            mat[16*i+k,col]=z
    return mat


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("results","library","output"):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    mt=a.results/"physical-fk-pure-primitive-source-20261119"
    files={'clifford':mt/'null-clifford-section-complete-fixture.json',
           'metric':mt/'null-metric-clifford-fixture.json','A3_plan':mt/'strict-A3-formal-plan.bin'}
    cl,metric=(json.loads(files[k].read_bytes()) for k in ('clifford','metric'))
    wire=files['A3_plan'].read_bytes();assert sha(files['A3_plan'])==PLAN_SHA
    lib=CDLL(str(a.library));rk=lib.frozen_socle_rank
    rk.argtypes=[c_void_p,c_long,c_long,c_ulong];rk.restype=c_long
    def rank(m):
        assert m.dtype==np.int32 and m.flags.c_contiguous
        n,c=m.shape
        return [rk(m.ctypes.data,n,c,p) for p in (65537,131071)]

    all_weights={}
    for w in (3,1,-1,-3):
        _,h,_,A=templates(cl,metric,wire,w,active_only=False)
        all_weights[w]=[exact_weighted_support(metric_weights(h,metric),w+1),
                        exact_weighted_support(A_weights(A),w+3)]
        print("weight",w,all_weights[w],flush=True)
        if w==1:
            M=formal_metric_matrix(h,metric)
        if w==3:
            H=formal_A3_matrix(A)
    s=exact_weighted_support(A_weights(scalar_templates(cl,wire)),2)
    # Metric scale is -2 eta Psi, with no radical insertions and boost zero.
    m_rank=rank(M)
    assert m_rank==[45,45]
    a_rank=rank(H)
    rest_rank=rank(np.ascontiguousarray(H[16:]))
    print("formal A3",a_rank,rest_rank,flush=True)
    # Removing the 16 rows of a fixed transverse form does not change any
    # other output. A rank gap is tested separately by a rational witness.
    dims={}
    for g in (31,33,35):
        fields=sum(n*comb(16,(g-b)//2) for b,n in ((-3,16),(-1,145),(1,144),(3,16))
                   if 0 <= (g-b)//2 <=16)
        pure_gauges=sum(n*comb(16,(g+1-b)//2) for b,n in ((0,1),(2,9),(4,1))
                       if 0 <= (g+1-b)//2<=16)
        f=45 if g==31 else 0
        dims[g]={"source":fields*256,"curvature_rank":f*256,"curvature_kernel":(fields-f)*256,
                 "vector_image":pure_gauges*256,"kernel_modulo_vectors":(fields-f-pure_gauges)*256}
    out={"schema":"11d-frozen-null-full-source-high-grades-v1","inputs":{k:sha(x) for k,x in files.items()},
         "independent_weighted_metric_A3_templates":all_weights,"scale_A3_templates":s,
         "grade31_radical_metric_operator":{"rows":45,"columns":144*16,"rank":45},
         "grade31_A3_high_frame_formal_ranks":a_rank,"same_A3_formal_ranks_after_deleting_one_form":rest_rank,
         "grade31_A3_formal_upper_bound_note":"No rational upper claim for the formal A3 test unless saturated; compare actual source results separately.",
         "kernel_counts_on_a_minimal_Clifford_column":dims}
    a.output.write_text(json.dumps(out,indent=2)+"\n")
    print(out)


if __name__=="__main__":
    main()
