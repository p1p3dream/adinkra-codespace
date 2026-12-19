"""Exact exclusion of original (0,2)/(2,0) at full visible rank four."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

from p05_doublet_carrier_spin4_complement_extended16 import entries, mf
from p05_doublet_carrier_spin4_returns import read


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    r,h=read('p05_doublet_carrier_rank3_low_mismatch_atlas-20261202.json',
             '5fc1aac3b3b4955a564d1d19f5376d439b73bed8ab7281f04026440a8c8ac59e')
    z,zh=read('p05_doublet_carrier_rank3_middle_zero_line_atlas-20261202.json',
              'e7238232554ac4ddacffda21127a6e83bdf8ef973ebfddafafc419ef883ee9ab')
    g,gh=read('p05_doublet_carrier_rank4_graph_budgets-20261202.json',
              '2c3cea882e2ed8811235087dfd035fc51a141a73db5f544b7b5525c559fa672f')
    G=mf(16,16,r['coframe_inverse'])
    cases=[]; J=[]
    for i,d in enumerate(z['mixed_mismatch_cases']):
        M=G*mf(16,4,d['middle_to_outer_probe_map'])
        assert M.extract(list(range(4,12)),list(range(4))).is_zero_matrix
        A=M.extract([2*i,2*i+1,12+2*i,13+2*i],list(range(4)))
        det=A.det()
        assert det
        cases.append(dict(rank_two_side=d['isotype'],restricted_outer_to_probe=entries(A),
                          inverse=entries(A.inv()),determinant=str(A.domain.to_sympy(det))))
        J.append(M.extract([0,1,2,3,12,13,14,15],list(range(4))))
    assert J[0].hstack(J[1]).rank()==8
    out=dict(schema='p05-rank-four-zero-two-graph-pair-excluded-v1',atlas_sha256=h,
             probe_maps_sha256=zh,rank_four_budget_sha256=gh,cases=cases,
             joint_outer_to_probe_rank=8,
             excluded_original_graph_pairs=[[0,2],[2,0]],
             additional_zero_middle_facts={'two_two':'excluded','two_one_or_one_two':'outer projection exactly three and augmented ranks both three'},
             scope='total and visible rank four, fixed c=0; other original graph pairs remain')
    data=(json.dumps(out,indent=2)+'\n').encode()
    a.out.write_bytes(data);print(sha256(data).hexdigest())


if __name__=='__main__':
    main()
