#!/usr/bin/env python3
"""Full-rank metric quotient lift at source total grade 29."""
import argparse
from collections import defaultdict
from ctypes import CDLL,c_void_p,c_long,c_ulong
from itertools import combinations
import hashlib
import json
from pathlib import Path

import numpy as np

from check_frozen_flat_a3_injectivity import accum,axpy
from check_frozen_null_socle_source_preimage import get_chart
from check_frozen_null_source_high_grades import TRANS,FORMS,exact_weighted_support,metric_weights
from probe_frozen_null_next_frame_hook import exact_raw_metric_columns
from verify_descendant_prolongation_certificate import sha


def metric_head(cl,bank,w):
    qs=defaultdict(dict)
    cols=get_chart(cl,w)
    for j,(_,frame) in enumerate(cols):
        for v,s,coef in frame:
            if not v:
                continue
            for (d,i),c in bank[(v-1)*32+s].items():
                y=16*c*coef
                assert y.denominator==1
                accum(qs[i],(j,1<<d),y.numerator)
    return qs


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("results","library","output"):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    mt=a.results/"physical-fk-pure-primitive-source-20261119"
    paths={'clifford':mt/'null-clifford-section-complete-fixture.json',
           'metric':mt/'null-metric-clifford-fixture.json'}
    cl,metric=(json.loads(paths[k].read_bytes()) for k in ('clifford','metric'))
    bank=list(exact_raw_metric_columns(cl,metric))
    idx={tuple(x):i for i,x in enumerate(metric["h_component_labels"])}
    h1=metric_head(cl,bank,1)
    hm=metric_head(cl,bank,-1)
    exact_weighted_support(metric_weights(h1,metric),2)
    exact_weighted_support(metric_weights(hm,metric),0)
    pairs=list(combinations(range(16),2))
    one=np.zeros((45*16,144*120),dtype=np.int32)
    for o,t in enumerate(FORMS):
        for (j,d),x in h1[idx[t]].items():
            assert d.bit_count()==1 and d>>16
            r=d.bit_length()-17
            for k,(u,v) in enumerate(pairs):
                if r==u:
                    one[16*o+v,j*120+k]=(-1)**u*x
                elif r==v:
                    one[16*o+u,j*120+k]=(-1)**(v-1)*x
    two=np.zeros((9,144*16),dtype=np.int32)
    for k,j in enumerate(TRANS):
        z=axpy(dict(hm.get(idx[0,j],{})),hm.get(idx[1,j],{}),-1)
        for (i,d),x in z.items():
            assert d.bit_count()==1 and d>>16
            r=d.bit_length()-17
            two[k,i*16+r]=(-1)**r*x
    rk=CDLL(str(a.library)).frozen_socle_rank
    rk.argtypes=[c_void_p,c_long,c_long,c_ulong];rk.restype=c_long
    def check(m):
        r,c=m.shape
        ranks=[rk(m.ctypes.data,r,c,p) for p in (65537,131071)]
        assert ranks==[r,r],ranks
        return {'rows':r,'cols':c,'two_prime_ranks':ranks,
                'nonzero':int(np.count_nonzero(m)),
                'sha256_int32':hashlib.sha256(m.astype('<i4').tobytes()).hexdigest()}
    one_report=check(one)
    print('transverse d15',one_report,flush=True)
    two_report=check(two)
    print('n-transverse d16',two_report,flush=True)
    result={'schema':'11d-frozen-grade29-metric-triangular-rank-v1',
            'input_sha256':{k:sha(v) for k,v in paths.items()},
            'Hplus1_radical14_to_transverse_metric_radical15':one_report,
            'Hminus1_radical15_to_n_transverse_metric_radical16':two_report,
            'full_ordinary_metric_curvature_rank_on_minimal_column':(45*16+9)*256,
            'proof':'Fix the n-transverse output with Hminus1, then fix transverse with Hplus1 without changing the n-transverse output.'}
    a.output.write_text(json.dumps(result,indent=2)+'\n')
    print(result)


if __name__=='__main__':
    main()
