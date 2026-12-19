"""A fixed negative diagonal excludes negative-semidefinite H33 at c=0."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

from p05_doublet_carrier_spin4_complement_rank2_h33 import detector
from p05_doublet_carrier_spin4_complement_rank22_transfer import high_type
from p05_doublet_carrier_spin4_returns import read
from p05_doublet_gauge_spin32 import s
from p05_doublet_uncontracted_active_dual_star import inertia


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--out',type=Path,required=True)
    args=ap.parse_args()
    joint,h=read('p05_doublet_carrier_spin4_complement_joint_transfer-20261202.json',
                 '2b95cc39f83be665f4a7abf886c886ad931dad9430c32491e5b4500cc96ff1b5')
    mat,mh=read('p05_doublet_carrier_spin4_complement_joint_transfer_matrix-20261202.json',
                joint['witness_matrix_sha256'])
    rows=[]
    for side,k in [('1,3',12),('3,1',28)]:
        S,_,weights,_,_=detector(side,joint,mat)
        ii=inertia(S)['inertia']; assert ii==[9,5,0]
        w=[int(S.domain.to_sympy(v)) for v in weights]; assert w==[4,2,4]
        b=mat['blocks'][side];n=joint['isotypes'][side]['adapted_size']
        diag=next(v for r,c,v in b['base'] if r==k and c==k)
        assert s.Rational(diag)==s.Rational(-501877090496282624,54185534244957)
        support=[(mat['selected_high_rows'][i],v) for ij,i,v in b['transfer'] if ij==k*(n+1)]
        assert all(high_type(i)=='forbidden' for i,_ in support)
        rows.append(dict(side=side,negative_diagonal_index=k,negative_diagonal=diag,
                         only_transfer_entries=support,protected_baseline_inertia=ii,
                         negative_of_transfer_choi_weights=w))
    obj=dict(source_joint_sha256=h,source_matrix_sha256=mh,rows=rows,
             conclusion='H33 negative semidefinite implies a PSD update of each protected principal detector, preserving at least nine positive directions. Each full tensor also has a fixed negative diagonal, so rank at least ten on each side, exceeding c=0 cap nine. No rank, graph, or chiral-factor assumption.')
    data=(json.dumps(obj,indent=2)+'\n').encode();args.out.write_bytes(data)
    print(sha256(data).hexdigest())


if __name__=='__main__':
    main()
