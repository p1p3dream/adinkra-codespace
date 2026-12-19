"""Literal split-core inputs and metric elimination on the (0,0) rank-three stratum."""
import argparse
import json
from hashlib import sha256
from pathlib import Path
from p05_doublet_carrier_spin4_complement_extended16 import bind, entries
from p05_doublet_carrier_spin4_returns import da, read
from p05_doublet_uncontracted_active_dual_star import inertia


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args()
    _,ah=read('p05_doublet_carrier_rank3_low_mismatch_atlas-20261202.json',
              '5fc1aac3b3b4955a564d1d19f5376d439b73bed8ab7281f04026440a8c8ac59e')
    sf,T,N,refs=bind();F=T*N;visible=list(range(2,18))
    Q=[]
    for side in sf:
        graph=side['L'].extract([14,15],list(range(14)))
        Q.extend((graph*k-z).extract([0,1],visible) for k,z in zip(side['K'],side['Z']))
    combined=Q[0].vstack(*Q[1:]);Fv=F.extract(visible,list(range(6)))
    assert combined.rank()==10 and Fv.rank()==6 and (combined*Fv).is_zero_matrix
    records=[]
    for side in sf:
        K=[k*F for k in side['K']];S=side['Si']
        supports=[sorted({i for i,j in k.to_dok()}) for k in K]
        assert supports==[list(range(4)),list(range(8,14)),list(range(4,8))]
        assert S.extract(list(range(8)),list(range(8,14))).is_zero_matrix
        P=S.extract(supports[0],supports[2]);det=P.det();assert det
        A,B,C=K
        g0,g1,g2,g02=da(A)*S*A,da(B)*S*B,da(C)*S*C,da(A)*S*C
        half=g1.scalarmul(g1.domain.one/2)
        H=(half-g0).hstack(-g02).vstack((-da(g02)).hstack(half-g2))
        records.append(dict(outer_pairing_determinant=str(P.domain.to_sympy(det)),
                            outer_channel_row_supports=[supports[0],supports[2]],
                            G11=entries(g1),outer_form_after_middle_zero=entries(H),
                            outer_form_inertia=inertia(H)['inertia']))
    result=dict(atlas_sha256=ah,source=refs,joint_graph_kernel_dimension=6,side_data=records,
                rank_bound='outer core rank >=2 for all rank-three metrics on the joint zero graph; total core rank t is 2,3 or 4 if cap passes',
                escape='one escaping cross direction requires t=2, middle core zero, outer rank two, and zero remaining Schur restriction; otherwise no escape')
    blob=(json.dumps(result,indent=2)+'\n').encode()
    args.out.write_bytes(blob);print(sha256(blob).hexdigest())

if __name__=='__main__':
    main()
