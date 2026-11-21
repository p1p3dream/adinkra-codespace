#!/usr/bin/env python3
"""Build a short exact PBW path basis for theta26 20100 to D5 120."""

import itertools
import json
import struct
from pathlib import Path

from p06_psi_gamma_traceless_highest import source_step
from p06_grade20_q3_20100_120_probe import d5_highest

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'docs/11d-offshell-work/P06'
SEED=BASE/'actual-image-curvature-fourform-grade20-q3-20100-theta26-highest.bin'
P=65521

def independent(state,pivots):
    row={k:v%P for k,v in state.items() if v%P}
    while row:
        key=min(row);factor=row[key]
        if key not in pivots:
            inv=pow(factor,-1,P)
            pivots[key]={k:(v*inv)%P for k,v in row.items() if (v*inv)%P}
            return True
        for k,v in pivots[key].items():
            x=(row.get(k,0)-factor*v)%P
            if x:row[k]=x
            else:row.pop(k,None)
    return False

def main():
    blob=SEED.read_bytes();assert blob[:8]==b'P06G3HW1'
    count=struct.unpack_from('<I',blob,8)[0]
    seed=dict(struct.unpack_from('<Iq',blob,12+12*i) for i in range(count))
    basis={(0,0,0,0,0):[((),seed)]}
    profile=[]
    for total in range(1,11):
        levels=[c for c in itertools.product(range(3),repeat=5) if sum(c)==total]
        for c in levels:
            accepted=[];pivots={}
            for root in range(5):
                if not c[root]:continue
                prev=list(c);prev[root]-=1;prev=tuple(prev)
                for path,state in basis.get(prev,[]):
                    candidate=source_step(state,root,False)
                    if candidate and independent(candidate,pivots):accepted.append((path+(root,),candidate))
            if accepted:basis[c]=accepted
        profile.append([total,len(levels),sum(len(basis.get(c,[])) for c in levels),
                        max((len(state) for c in levels for _,state in basis.get(c,[])),default=0)])
        print('level',profile[-1],flush=True)
    final=basis[(2,2,2,2,2)]
    print('final paths',len(final),'highest singles',sum(d5_highest(s) for _,s in final))
    print([path for path,_ in final])
    out=BASE/'actual-image-curvature-fourform-grade20-q3-20100-pbw-path-basis.json'
    out.write_text(json.dumps({'schema':'p06-grade20-q3-20100-pbw-path-basis-v1',
                               'modulus':P,'profile':profile,'final_paths':[list(p) for p,_ in final],
                               'final_rank_mod_p':len(final)},indent=2)+'\n')

if __name__=='__main__':main()
