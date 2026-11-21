#!/usr/bin/env python3
"""Grade-27 closed-Rarita projection from the high frame, with metric fixed."""
import argparse
from collections import defaultdict
from ctypes import CDLL,c_void_p,c_long,c_ulong
import hashlib
import json
from pathlib import Path

import numpy as np

from check_frozen_g29_high_head import bank,ACT
from check_frozen_g27_metric_triangular import tag_combinations
from check_frozen_g27_matter_radical_packets import xor_bits
from check_frozen_null_socle_source_preimage import PLAN_SHA,templates
from verify_descendant_prolongation_certificate import sha


def stack(T,Y):
    # Strip each single active derivative into its own independent row.
    out=[]
    for r,terms in sorted(T.items()):
        out.append((0,r,0,{(j,w>>16):v for (j,w),v in terms.items()}))
    for r,terms in sorted(Y.items()):
        active=defaultdict(dict)
        for (j,w),v in terms.items():
            d=(w&ACT).bit_length()-1
            active[d][j,w>>16]=v
        for d,t in sorted(active.items()):
            out.append((1,r,d,t))
    return out


def prepare(T,Y,tags,chosen):
    terms=stack(T,Y)
    pin=tag_combinations(4)
    rowb=defaultdict(list)
    for kind,cap,d,t in terms:
        u,={tags[j]^xor_bits(w) for j,w in t}
        for a in (chosen if kind else range(16)):
            rowb[u^a].append((kind,cap,d,a,t))
    for t in range(16):
        src=[(j,w) for j,c in enumerate(tags) for w,m in pin if c^m==t]
        pos={q:i for i,q in enumerate(src)}
        rows=rowb[t]
        m=np.zeros((len(rows),len(src)),dtype=np.int32)
        for i,(_,cap,d,a,z) in enumerate(rows):
            bit=1<<a
            for (j,rad),coef in z.items():
                if rad&bit:
                    continue
                j0=pos[j,rad|bit]
                es=sum(k-int(a<k) for k in range(16) if rad>>k&1)
                coefficient=coef * (-1)**es
                assert not m[i,j0] and -(1<<31)<coefficient<(1<<31)
                m[i,j0]=coefficient
        yield t,[q[:4] for q in rows],m


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('results','library','output'):
        p.add_argument(k,type=Path)
    p.add_argument('--missing',type=int,nargs='+',required=True)
    a=p.parse_args()
    assert len(set(a.missing))==len(a.missing) and all(0<=k<16 for k in a.missing)
    mt=a.results/'physical-fk-pure-primitive-source-20261119'
    files={'clifford':mt/'null-clifford-section-complete-fixture.json',
           'metric':mt/'null-metric-clifford-fixture.json','A3_plan':mt/'strict-A3-formal-plan.bin'}
    cl,metric=(json.loads(files[k].read_bytes()) for k in ('clifford','metric'))
    wire=files['A3_plan'].read_bytes()
    assert sha(files['A3_plan'])==PLAN_SHA
    tag,h,_,A=templates(cl,metric,wire,3,active_only=False)
    T,Y=bank(A,cl,include_b=True,add_b_to_rarita=False)
    assert len(T)==93 and len(Y)==144
    f=CDLL(str(a.library));rk=f.frozen_socle_rank
    rk.argtypes=[c_void_p,c_long,c_long,c_ulong];rk.restype=c_long
    parts=[]
    for t,rows,x in prepare(T,Y,tag,a.missing):
        keep=np.array([r[0]==0 or r[2]!=0 for r in rows],dtype=bool)
        y=np.ascontiguousarray(x[keep])
        def rank(m):
            ans=[rk(m.ctypes.data,*m.shape,z) for z in (65537,131071)]
            assert ans[0]==ans[1]
            return ans[0]
        ru=rank(x)
        rd=rank(y)
        print(t,ru,rd,x.shape,flush=True)
        parts.append(dict(xor=t,rows=len(rows),cols=x.shape[1],
                          full_formal_rank=ru,without_active_d0_rows_rank=rd,
                          sha256_int32=hashlib.sha256(x.astype('<i4').tobytes()).hexdigest()))
    total=sum(z['full_formal_rank'] for z in parts)
    less=sum(z['without_active_d0_rows_rank'] for z in parts)
    res={"schema":"11d-grade27-high-frame-selected-closed-matter-rank-v1",
         "inputs":{k:sha(v) for k,v in files.items()},
         "selected_missing_target_radical_labels":a.missing,
         "formal_rank_full":total,"formal_rank_without_d0_rows":less,
         "actual_pure_d0_rank_is_certified":False,
         "scope":"Formal lower bounds only. Subtraction requires an independent upper bound for the deleted-row rank.",
         "blocks":parts}
    a.output.write_text(json.dumps(res,indent=2)+'\n')
    print(total,less,flush=True)


if __name__=='__main__':
    main()
