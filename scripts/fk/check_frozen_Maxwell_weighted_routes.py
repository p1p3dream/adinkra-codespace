#!/usr/bin/env python3
"""Compare the compact native generator against direct Clifford multiplication."""

import argparse
from collections import defaultdict,Counter
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from check_frozen_Maxwell_degree31_routes import antisym
from transport_frozen_Maxwell_receivers import digest


def run(t,out):
    src=np.fromfile(t/'source-keys.u32',dtype='<u4').reshape(-1,3)
    words=np.fromfile(t/'A3-words.u32',dtype='<u4')
    cap={int(m):j for j,m in enumerate(words)}
    c=np.fromfile(t/'B-imag.i32',dtype='<i4').reshape(32,32)
    B=[[(j,complex(0,int(x))) for j,x in enumerate(row) if x] for row in c]
    H=np.fromfile(t/'A3-route-offsets.u64',dtype='<u8')
    R=np.memmap(t/'A3-routes.bin',dtype='<i4',mode='r',shape=(int(H[-1]),3))
    groups=defaultdict(list)
    for j,(m,h,k) in enumerate(src):
        groups[(int(m).bit_count(),int(k))].append(j)
    selected={i for r in groups.values() for i in (r[0],r[len(r)//2],r[-1])}
    actual=defaultdict(lambda:defaultdict(complex))
    take=np.flatnonzero(np.isin(R[:,1],list(selected)))
    for q in take:
        i,j,k=map(int,R[q])
        w=int(np.searchsorted(H,q,side='right'))-1
        actual[j][w,i]+=pow(4096j,abs(k)-1)*(1 if k>0 else -1)
    checks=Counter()
    for j in sorted(selected):
        m,h,k=map(int,src[j])
        must={}
        for d in ((0,2) if k else (1,3)):
            for q,w in enumerate(combinations(range(32),d)):
                a=h*4960+q if d==3 else 320*4960+h*32+q if d==1 else 320*(4960+32)+q if d==2 else 320*(4960+32)+496
                for v,z in antisym(w,m,B,cap).items():
                    must[v,a]=z
                checks[f'{m.bit_count()}:{d}']+=1
        assert must=={k:v for k,v in actual[j].items() if v},j
    report=dict(schema='11d-frozen-Maxwell-weighted-native-route-canary-v1',
        packet_sha256=digest(t/'packet.json'),compiled_route_sha256=digest(t/'A3-routes.bin'),
        independent_source_slices=len(selected),complete_operator_words_checked=sum(checks.values()),
        exact_word_cells_by_source_grade_and_operator_degree=checks)
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(len(selected),sum(checks.values()),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('stage',type=Path)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    run(a.stage,a.out)
