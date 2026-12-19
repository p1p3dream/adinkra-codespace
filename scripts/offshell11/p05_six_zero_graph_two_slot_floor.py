"""Certify the individual outer slot rank floors in the t=2, (0,0) chart."""
import argparse
import json
from hashlib import sha256
from pathlib import Path
from p05_doublet_carrier_spin4_complement_extended16 import bind, entries
from p05_doublet_carrier_spin4_returns import da,read
from p05_doublet_uncontracted_active_dual_star import inertia


def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--out',type=Path,required=True)
    args=ap.parse_args()
    _,rh=read('six-rank-three-zero-graph-core-20261202.json',
              '821567d012305f308c5d62a68b864fb246ec17c6a9a56e1f9c6adaa68aae8722')
    ss,T,N,refs=bind();rows=[]
    for sd in ss:
        B,M,C=[k*T*N for k in sd['K']]
        Si=sd['Si'];G=da(M)*Si*M
        for k,(first,other) in enumerate(((B,C),(C,B))):
            K=first.nullspace(divide_last=True).transpose()
            assert K.shape==(6,2) and (first*K).is_zero_matrix
            H=G.scalarmul(G.domain.one/2)-da(other)*Si*other
            compressed=da(K)*H*K
            assert compressed.det()
            rows.append(dict(slot=(0,2)[k],kernel=entries(K),compression=entries(compressed),
                             determinant=str(compressed.domain.to_sympy(compressed.det())),
                             inertia=inertia(compressed)['inertia']))
    obj=dict(source_core_receipt=rh,source=refs,sides_and_slots=rows,
             scope='On (0,0) with total compressed rank two, each outer-channel slot restricted to the visible plane must have rank at least two. No exclusion at higher ranks of the slots or the core.')
    blob=(json.dumps(obj,indent=2)+'\n').encode();args.out.write_bytes(blob);print(sha256(blob).hexdigest())

if __name__=='__main__':main()
