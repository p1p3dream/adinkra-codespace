"""Verify coefficient prerequisites for the full rank-three zero/zero no-go."""
import argparse
import json
from hashlib import sha256
from pathlib import Path

from p05_doublet_carrier_spin4_complement_extended16 import mf
from p05_doublet_carrier_spin4_returns import read


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    b,bh=read('p05_doublet_carrier_rank3_probe_square-20261202.json',
              'cd29bf17817825413221d2ccbcef741ccfe4e58f89964e40ae467b5a27e534e5')
    z,zh=read('p05_doublet_carrier_rank3_tn_no_zero_escape-20261202.json',b['source_forced_escape_sha256'])
    w,wh=read('p05_doublet_carrier_rank3_tn_cross_split-20261202.json',z['source_cross_split_sha256'])
    rec=[]
    for side,(base,d,cs) in enumerate(zip(b['checks'],z['cases'],w['sides'])):
        assert base['isotype']==d['isotype']==cs['isotype']
        A,B=[mf(6,4,m) for m in d['outer_maps']]
        x,y=[mf(4,2,m) for m in d['intersection_preimage_basis']]
        assert A.rank()==B.rank()==4 and A.hstack(B).rank()==6
        assert A*x==B*y and x.hstack(y).rank()==4
        M=mf(4,4,d['coefficient_matrix'])
        assert M.det()
        cb=[mf(3,6,z) for z in base['channel_coefficients']]
        for i,X in enumerate(cb):
            assert X.extract([0,2],[0,1]).is_zero_matrix
            assert X.extract([1],[2,3,4,5]).is_zero_matrix
            assert X.extract([1],[0,1]).to_Matrix().tolist()==(
                [[X.domain.to_sympy(X.domain.imag_unit),0]] if i==0 else
                [[0,X.domain.to_sympy(X.domain.imag_unit)]])
        rec.append(dict(isotype=d['isotype'],outer_span_rank=6,shared_preimages_rank=4,
                        nonzero_bidegree_determinant=d['determinant']))
    f=dict(schema='p05-rank-three-double-zero-entire-chart-exclusion-v1',
           source_probe_square_sha256=bh,source_moment_sha256=zh,source_cross_split_sha256=wh,
           cases=rec,scope='excludes (0,0) at genuine rank three for the fixed c=0 returns; no core-rank assumption, all metric signatures. Does not test (1,0),(0,1),(1,1).')
    v=(json.dumps(f,indent=2)+'\n').encode();a.out.write_bytes(v)
    print(sha256(v).hexdigest())


if __name__=='__main__':
    main()
