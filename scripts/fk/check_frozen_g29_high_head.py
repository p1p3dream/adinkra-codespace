#!/usr/bin/env python3
"""Exact grade-29 high-frame probe, including the coupled null Rarita equation."""
import argparse
from collections import defaultdict
from ctypes import CDLL,c_void_p,c_long,c_ulong
from functools import reduce
from itertools import combinations
import json
from operator import xor
from pathlib import Path

import numpy as np

from check_frozen_flat_a3_injectivity import accum
from check_frozen_null_socle_source_preimage import PLAN_SHA, ds, templates, word_tag
from check_frozen_null_source_high_grades import (
    TRANS, exact_weighted_support, metric_weights,
)
from verify_descendant_prolongation_certificate import sha

ACT=(1<<16)-1
RADTRIPLES=tuple(combinations(range(16),3))


def left(d,w):
    bit=1<<d
    if bit&w and d>=16:
        return None
    return w^bit,(-1)**((w>>(d+1)).bit_count())


def bank(A,cl,include_b=False,add_b_to_rarita=True):
    """Stack the transverse A3 rows and exact flat-matter residual rows."""
    g=cl['gamma_columns']
    ci=cl['C_inverse_columns']
    Y=defaultdict(dict)
    Ts={}
    T_B={}
    for m,entries in A.items():
        if m&3 in (0,3):
            assert all(q>>16 and not q&ACT and (q>>16).bit_count()==3 for _,q in entries)
            (T_B if m&3 else Ts)[m]=entries
        elif m&3==2:
            p=m^2
            axes=[i for i in TRANS if p>>i&1]
            assert len(axes)==2
            assert entries==A[m^3]
            for d in range(16,32):
                nd,sg=ci[d]
                p0,s0=g[0][nd]
                p1,s1=g[1][nd]
                assert p0==p1 and s0==s1
                for j,k,sign in ((axes[0],axes[1],1),(axes[1],axes[0],-1)):
                    t,s=g[j][p0]
                    assert t>=16
                    for (h,w),value in entries.items():
                        z=left(d,w)
                        if z is not None:
                            wr,sn=z
                            # P T_9 = - T_9 P.
                            accum(Y[k,t],(h,wr),-2*s*sg*s0*sign*value*sn)
    for m,entries in T_B.items() if add_b_to_rarita else ():
        j=(m^3).bit_length()-1
        assert j in TRANS and m==(3|(1<<j))
        for d in range(16):
            t,c=ci[d]
            assert t>=16
            jt,sg=g[j][t]
            for (h,w),v in entries.items():
                z=left(d,w);assert z is not None
                wr,sn=z
                accum(Y[j,t],(h,wr),v*sn*c)
                for k in TRANS:
                    out,p=g[k][jt]
                    accum(Y[k,out],(h,wr),-v*sn*c*p*sg)
    assert all((q>>16).bit_count()==3 and (q&ACT).bit_count()==1 for r in Y.values() for _,q in r)
    if include_b:Ts.update(T_B)
    return Ts,{k:v for k,v in Y.items() if v}


def matrices(tags,Ts,Y):
    rt={((0,k),0):v for k,v in Ts.items()}
    rt.update({((1,)+k,d):{} for k in Y for d in range(16)})
    for k,v in Y.items():
        for (j,w),c in v.items():
            d=(w&ACT).bit_length()-1
            accum(rt[(1,)+k,d],(j,w^1<<d),c)
    # Independent formal inputs are the source spin slot and the three
    # omitted radicals. The fixed orientation can be put in the input.
    rm={sum(1<<x for x in t)<<16:i for i,t in enumerate(RADTRIPLES)}
    labels=tuple(sorted(rt))
    blocks=defaultdict(list)
    for row in labels:
        v=rt[row]
        if v:
            tag,={tags[j]^reduce(xor,(x-16 for x in range(16,32) if w>>x&1),0)
                  for j,w in v}
        else:
            continue
        blocks[tag].append(row)
    for tag,rs in sorted(blocks.items()):
        cs=[(j,k) for j,b in enumerate(tags) for k,t in enumerate(RADTRIPLES)
            if b^reduce(xor,t,0)==tag]
        ix={k:i for i,k in enumerate(cs)}
        m=np.zeros((len(rs),len(cs)),dtype=np.int32)
        for i,r in enumerate(rs):
            for (j,w),v in rt[r].items():
                c=ix[j,rm[w]]
                assert not m[i,c]
                m[i,c]=v
        yield tag,rs,cs,m
    assert len(labels)==len(Ts)+16*len(Y)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("results","library","output"):
        p.add_argument(k,type=Path)
    p.add_argument('--include-b',action='store_true')
    a=p.parse_args()
    mt=a.results/"physical-fk-pure-primitive-source-20261119"
    files={'clifford':mt/'null-clifford-section-complete-fixture.json',
           'metric':mt/'null-metric-clifford-fixture.json','A3_plan':mt/'strict-A3-formal-plan.bin'}
    cl,metric=(json.loads(files[k].read_bytes()) for k in ('clifford','metric'))
    wire=files['A3_plan'].read_bytes();assert sha(files['A3_plan'])==PLAN_SHA
    tag,h,_,A=templates(cl,metric,wire,3,active_only=False)
    exact_weighted_support(metric_weights(h,metric),4)
    Ts,Y=bank(A,cl,a.include_b)
    rk=CDLL(str(a.library)).frozen_socle_rank
    rk.argtypes=[c_void_p,c_long,c_long,c_ulong];rk.restype=c_long
    import hashlib
    blocks=[]
    for t,r,c,m in matrices(tag,Ts,Y):
        ranks=[rk(m.ctypes.data,*m.shape,p) for p in (65537,131071)]
        assert ranks[0]==ranks[1]
        blocks.append({"sector":t,"rows":len(r),"cols":len(c),"ranks":ranks,
                       "nonzero":int(np.count_nonzero(m)),
                       "sha256_int32_rows":hashlib.sha256(m.astype('<i4').tobytes()).hexdigest()})
    out={"schema":"11d-frozen-grade29-high-frame-coupled-formal-rank-v1",
         "inputs":{k:sha(x) for k,x in files.items()},"include_b_potential_not_only_curvature":a.include_b,
         "T_rows":len(Ts),"U_spatial_active_spinor_rows":len(Y),"formal_full_rows":len(Ts)+16*len(Y),
         "formal_rows_with_support":sum(x['rows'] for x in blocks),
         "formal_input_columns":sum(x['cols'] for x in blocks),"rank_lower_bound":sum(x['ranks'][0] for x in blocks),
         "blocks":blocks}
    a.output.write_text(json.dumps(out,indent=2)+'\n')
    print({k:v for k,v in out.items() if k!='blocks'})


if __name__=='__main__':
    main()
