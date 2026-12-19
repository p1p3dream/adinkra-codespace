"""Check exact arrays for closing both rank-one cross-escape orientations on TN."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

from p05_doublet_carrier_spin4_complement_extended16 import mf
from p05_doublet_carrier_spin4_returns import read


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    r,h=read('p05_doublet_carrier_rank3_probe_square-20261202.json',
             'cd29bf17817825413221d2ccbcef741ccfe4e58f89964e40ae467b5a27e534e5')
    q,qh=read('p05_doublet_carrier_rank3_tn_no_zero_escape-20261202.json',r['source_forced_escape_sha256'])
    cases=[]
    for d,esc in zip(r['checks'],q['cases']):
        A,B=[mf(6,4,z) for z in esc['outer_maps']]
        x,y=[mf(4,2,z) for z in esc['intersection_preimage_basis']]
        C=mf(4,4,esc['coefficient_matrix'])
        assert A.rank()==B.rank()==4 and A.hstack(B).rank()==6
        assert A*x==B*y and x.hstack(y).rank()==4
        assert C.det()
        assert d['isotype']==esc['isotype']
        cases.append(dict(isotype=d['isotype'],outer_middle_escape_joint_preimage_rank=4,
                          outer_residual_concatenated_input_rank=6,
                          outer_escape_bidegree_determinant=esc['determinant']))
    out=dict(schema='p05-rank-three-tn-core-two-full-exclusion-v1',
             source_probe_square_sha256=h,source_no_zero_escape_sha256=qh,cases=cases,
             conclusion='All total core rank two is excluded at rank three, both original mismatches zero, fixed c=0 returns. Remaining common core ranks are three and four.',
             unused='No constraint from generic chiral fit or full tensor bottom is assumed.')
    b=(json.dumps(out,indent=2)+'\n').encode()
    a.out.write_bytes(b);print(sha256(b).hexdigest())


if __name__=='__main__':
    main()
