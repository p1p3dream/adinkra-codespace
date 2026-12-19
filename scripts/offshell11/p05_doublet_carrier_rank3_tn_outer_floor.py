"""Exact outer core rank floor on the rank-three double-zero graph chart."""
import argparse
import json
from hashlib import sha256
from pathlib import Path

from p05_doublet_carrier_spin4_complement_extended16 import TYPES, bind, entries
from p05_doublet_carrier_spin4_returns import read


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    old,oh=read('p05_doublet_carrier_rank3_low_mismatch_atlas-20261202.json',
                '5fc1aac3b3b4955a564d1d19f5376d439b73bed8ab7281f04026440a8c8ac59e')
    sf,T,N,refs=bind()
    F=T*N
    assert F.shape==(20,6) and F.rank()==6
    rows=list(range(14)); outrows=list(range(8)); midrows=list(range(8,14))
    x=list(range(4)); y=list(range(4,8)); joint=[]; local=[]
    for ty,d in zip(TYPES,sf):
        graph=d['L'].extract([14,15],rows)
        for K,Z in zip(d['K'],d['Z']):
            q=(graph*K-Z).extract([0,1],list(range(2,18)))
            joint.append(q)
            assert ((graph*K-Z)*F).is_zero_matrix
        k0,k1,k2=(K*F for K in d['K'])
        assert k0.extract(y+midrows,list(range(6))).is_zero_matrix
        assert k2.extract(x+midrows,list(range(6))).is_zero_matrix
        assert k1.extract(outrows,list(range(6))).is_zero_matrix
        assert d['Si'].extract(outrows,midrows).is_zero_matrix
        H=d['Si'].extract(x,y)
        assert H.rank()==4
        m0=k0.extract(x,list(range(6)));m2=k2.extract(y,list(range(6)))
        assert m0.rank()==m2.rank()==4 and m0.vstack(m2).rank()==6
        local.append(dict(isotype=ty,outer_a=entries(m0),outer_d=entries(m2),
                          cross_inverse_gram=entries(H),cross_det=str(H.domain.to_sympy(H.det()))))
    assert joint[0].vstack(*joint[1:]).rank()==10
    out=dict(schema='p05-rank-three-double-zero-mismatch-outer-floor-v1',
             atlas_sha256=oh,source=refs,exact_joint_zero_graph_coordinates=entries(F),
             local_certificates=local,universal_outer_core_rank_lower_bound=2,
             universal_middle_core_rank_upper_bound_at_c0_cap9=2,
             remaining_outer_middle_rank_pairs=[[2,0],[2,1],[2,2],[3,0],[3,1],[4,0]],
             scope='rank-three on sL=sR=0 only; no metric signature assumption and no conclusion on full tensor feasibility')
    b=(json.dumps(out,indent=2)+'\n').encode();a.out.write_bytes(b)
    print(sha256(b).hexdigest())


if __name__=='__main__':
    main()
