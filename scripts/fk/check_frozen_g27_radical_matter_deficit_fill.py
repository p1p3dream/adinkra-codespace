#!/usr/bin/env python3
"""Try the remaining grade-27 formal matter directions at fixed h and n-C."""
import argparse
from collections import defaultdict
from ctypes import CDLL,c_void_p,c_long,c_ulong
from functools import lru_cache
import hashlib
from itertools import combinations,product
import json
from math import lcm
from pathlib import Path
import struct

import numpy as np

from check_frozen_flat_a3_injectivity import accum,axpy
from check_frozen_g27_matter_radical_packets import radical_A3,prepare_banks,xor_bits
from check_frozen_g27_metric_triangular import tag_combinations
from check_frozen_g29_metric_triangular import metric_head
from check_frozen_null_socle_source_preimage import PLAN_SHA,get_chart,canonical
from check_frozen_null_source_high_grades import FORMS,TRANS
from lift_frozen_flat_a3_radical_rank import lift
from probe_frozen_null_next_frame_hook import exact_raw_metric_columns
from verify_descendant_prolongation_certificate import sha
from verify_frozen_physical_A3_socle_head import gamma_word


def get_H3_projection(cl,wire,rk,ns):
    chart=get_chart(cl,3)
    A=radical_A3(cl,wire,chart)
    keys=sorted(A)
    assert len(keys)==93
    result=[]
    p=2147483647
    for sector,nlow,a,r,c in prepare_banks([], [A[m] for m in keys],
                                          [t&15 for t,_ in chart],4,1,3,with_keys=True):
        assert not nlow
        rank=rk(a.ctypes.data,*a.shape,p)
        n=a.shape[0]-rank
        assert n==1,(sector,n)
        L=np.empty((n,len(r)),dtype=np.uint64)
        got=ns(a.ctypes.data,*a.shape,p,L.ctypes.data,len(L))
        assert got==n
        unit=[lift(int(v),p) for v in L[0]]
        den=lcm(*(d for q,d in unit))
        x=np.array([q*(den//d) for q,d in unit],dtype=np.int64)
        assert np.any(x) and np.max(np.abs(x))*int(np.max(np.abs(a)))*a.shape[0]<2**63
        assert not (x@a.astype(np.int64)).any()
        result.append((sector,{(keys[j],m):int(z) for (_,j,m),z in zip(r,x,strict=True) if z}))
    assert len(result)==16
    return result


def two_radical_A3(cl,wire,chart,mask_kinds=(0,3)):
    ci=cl['C_inverse_columns']
    g=cl['gamma_columns']
    by=[[] for _ in range(11)]
    for i,(_,v) in enumerate(chart):
        for a,s,c in v:
            by[a].append((i,s,c))

    @lru_cache(None)
    def gc(m,s):
        d,c=ci[s]
        t,sg=gamma_word(g,tuple(a for a in range(11) if m>>a&1),d)
        return t,-c*sg*(-1 if m&1 else 1)

    r=defaultdict(dict)
    for m,knd,k,l,v,_,coef in struct.iter_unpack('<7i',wire[12:]):
        if knd!=0 or (m&3) not in mask_kinds:
            continue
        for j,s,x in by[v]:
            f,z=gc(l,s)
            for e in range(32):
                q,y=gc(k,e)
                rad=[m for m in (q,e,f) if m>=16]
                if len(set(rad))!=2 or len(rad)!=2:
                    continue
                w,sg=canonical((q,e,f))
                c=w&65535
                assert c.bit_count()==1
                accum(r[m],(j,w>>16,c.bit_length()-1),2*coef*x*y*z*sg)
    return {k:v for k,v in r.items() if v}


def project(A,L):
    rows={}
    for t,terms in L:
        df={}
        for (m,w),x in terms.items():
            assert w.bit_count()==1
            for (j,rad,d),coef in A[m].items():
                if rad&w:
                    continue
                r=rad|w
                sign=(-1)**sum(a-(w&((1<<a)-1)).bit_count()
                               for a in range(16) if rad>>a&1)
                accum(df,(d,j,r),coef*x*sign)
        for d in range(16):
            rows[t,d]={(j,r):v for (e,j,r),v in df.items() if e==d}
    return rows


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('results','library','output'):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    mt=a.results/'physical-fk-pure-primitive-source-20261119'
    files={'clifford':mt/'null-clifford-section-complete-fixture.json',
           'metric':mt/'null-metric-clifford-fixture.json','A3':mt/'strict-A3-formal-plan.bin'}
    cl,m=(json.loads(files[k].read_bytes()) for k in ('clifford','metric'))
    wire=files['A3'].read_bytes();assert sha(files['A3'])==PLAN_SHA
    f=CDLL(str(a.library));rk=f.frozen_socle_rank;ns=f.frozen_socle_left_nullspace
    rk.argtypes=[c_void_p,c_long,c_long,c_ulong];rk.restype=c_long
    ns.argtypes=[c_void_p,c_long,c_long,c_ulong,c_void_p,c_long];ns.restype=c_long
    L=get_H3_projection(cl,wire,rk,ns)
    print("Exact 16-dimensional high-frame packet cokernel replayed",flush=True)
    H1=get_chart(cl,1);tags=[x&15 for x,_ in H1]
    idx={tuple(x):i for i,x in enumerate(m['h_component_labels'])}
    h1=metric_head(cl,list(exact_raw_metric_columns(cl,m)),1)
    Ms=[{(j,q>>16):v for (j,q),v in h1[idx[x]].items() if q>>16} for x in FORMS]
    a1=radical_A3(cl,wire,H1)
    N=[axpy(dict(a1[((1<<j)|(1<<k)|2)]),a1[((1<<j)|(1<<k)|1)],-1)
       for j,k in combinations(TRANS,2)]
    A=two_radical_A3(cl,wire,H1)
    D=project(A,L)
    actual_tags={}
    for (u,d),terms in D.items():
        if terms:
            t,={tags[j]^xor_bits(mask) for j,mask in terms}
            actual_tags[u,d]=t
    offsets=sorted({t^u^d for (u,d),t in actual_tags.items()})
    print("formal cokernel/derivative tag offsets",offsets,flush=True)
    data=[]
    for t,nlow,low,r,c in prepare_banks(Ms,N,tags,3,1,3,with_keys=True):
        ci={x:j for j,x in enumerate(c)}
        keys=[(u,d) for u,d in sorted(D) if actual_tags.get((u,d),-1)==t]
        M=np.zeros((len(r)+len(keys),len(c)),dtype=np.int32)
        M[:len(r)]=low
        for i,k in enumerate(keys,len(r)):
            for (j,rad),v in D[k].items():
                assert ci[j,rad]>=0 and -(1<<31)<v<(1<<31), (j,rad,v)
                M[i,ci[j,rad]]=v
        ranks=[rk(M.ctypes.data,*M.shape,p) for p in (65537,131071)]
        assert ranks[0]==ranks[1]
        data.append({"xor":t,"base_rows":len(r),"extra_rows":len(keys),"rows":M.shape[0],
                     "cols":M.shape[1],"ranks":ranks,
                     "sha256_int32":hashlib.sha256(M.astype('<i4').tobytes()).hexdigest()})
        print(t,ranks,M.shape[0],flush=True)
    print("conditioned formal rank",sum(x['ranks'][0] for x in data)-5436,flush=True)
    output={"schema":"11d-grade27-Hplus1-deficit-fill-formal-v1","input_sha256":{k:sha(v) for k,v in files.items()},
            "Hplus3_exact_cokernel":{t:[[m,r,v] for (m,r),v in sorted(z.items())] for t,z in L},
            "conditioned_formal_rank_lower_bound":sum(x['ranks'][0] for x in data)-5436,
            "total_rank":sum(x['ranks'][0] for x in data),"total_rows":sum(x['rows'] for x in data),
            "formal_total_extra_rows":256,"extra_rows_with_support":len(actual_tags),
            "tag_offsets":offsets,"blocks":data}
    a.output.write_text(json.dumps(output,indent=2)+'\n')


if __name__=='__main__':
    main()
