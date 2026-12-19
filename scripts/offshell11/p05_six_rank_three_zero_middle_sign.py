"""Inertia bound for middle-zero cores in the rank-three joint-zero graph."""
import argparse
import json
from hashlib import sha256
from pathlib import Path
import sympy as s
from p05_doublet_carrier_spin4_complement_extended16 import mf
from p05_doublet_carrier_spin4_returns import read,da
from p05_doublet_uncontracted_active_dual_star import inertia
from p05_six_silent_one_form_exact import dm


def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--out',type=Path,required=True)
    args=ap.parse_args()
    raw,h=read('six-rank-three-zero-graph-core-20261202.json',
        '821567d012305f308c5d62a68b864fb246ec17c6a9a56e1f9c6adaa68aae8722')
    Z=dm(s.eye(6).col_join(s.eye(6)))
    sides=[]
    for r in raw['side_data']:
        H=mf(12,12,r['outer_form_after_middle_zero'])
        data=inertia(da(Z)*H*Z)
        assert data['inertia']==[2,4,0]
        sides.append(data)
    result=dict(source_sha256=h,probe='equal outer channel coordinates, Z=[I6;I6]',
       side_inertias=sides,scope='Any rank-three visible plane in the two zero graphs, with middle core zero, has a negative outer-core direction. With positive-definite inverse metric the six-coordinate outer core also has a positive direction, since the old outer inverse baseline has only five positive directions. In particular outer rank two is then mixed.')
    blob=(json.dumps(result,indent=2)+'\n').encode();args.out.write_bytes(blob);print(sha256(blob).hexdigest())


if __name__=='__main__':
    main()
