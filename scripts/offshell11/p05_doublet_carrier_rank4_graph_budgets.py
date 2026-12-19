"""Exact fixed-c=0 total-rank-four preflight, including off-image columns."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

from p05_doublet_carrier_spin4_complement_extended16 import TYPES, bind, entries, mf
from p05_doublet_carrier_spin4_complement_rank2_h33 import detector
from p05_doublet_carrier_spin4_returns import read
from p05_doublet_gauge_spin32 import s
from p05_doublet_uncontracted_active_dual_star import inertia


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    b,bh=read('p05_doublet_carrier_rank3_probe_square-20261202.json',
             'cd29bf17817825413221d2ccbcef741ccfe4e58f89964e40ae467b5a27e534e5')
    cl,clh=read('six-total-three-closeout-20261202.json')
    f,fh=read('p05_doublet_carrier_rank3_low_mismatch_atlas-20261202.json')
    r,rh=read('p05_doublet_carrier_spin4_complement_joint_transfer-20261202.json')
    w,wh=read('p05_doublet_carrier_spin4_complement_joint_transfer_matrix-20261202.json',r['witness_matrix_sha256'])
    sf,_,_,refs=bind()
    checks=[]; graphs=[]
    for i,(d,ty,probe) in enumerate(zip(sf,TYPES,b['checks'])):
        S,_,weights,_,_=detector(ty,r,w)
        assert inertia(S)['inertia']==[9,5,0] and [int(S.domain.to_sympy(x)) for x in weights]==[4,2,4]
        # If the visible block is nonpositive, the principal detector has
        # nine positive directions; the fixed exterior diagonal adds a negative one.
        row=[12,28][i]
        target=w['blocks'][ty]
        n=r['isotypes'][ty]['adapted_size']
        k=next(v for x,y,v in target['base'] if x==y==row)
        assert s.Rational(k)<0
        assert [(w['selected_high_rows'][j],v) for ij,j,v in target['transfer'] if ij==row*(n+1)]==[(288+4*i,'16')]
        L=d['L'].extract([14,15],list(range(14)))
        q=[(L*K-Z).extract([0,1],list(range(2,18))) for K,Z in zip(d['K'],d['Z'])]
        A=q[0].vstack(*q[1:])
        assert A.rank()==6
        graphs.append(A)
        # For an active rank-one off-image row w=(w0,w1), the three
        # six-probe rows w C_a have rank 3 by their parity-separated basis.
        C=[mf(3,6,x) for x in probe['channel_coefficients']]
        assert C[0].extract(list(range(3)),[1,3,5]).is_zero_matrix
        assert C[1].extract(list(range(3)),[0,2,4]).is_zero_matrix
        T=C[0].extract(list(range(3)),[0,2,4])
        assert T==C[1].extract(list(range(3)),[1,3,5]) and T.det()
        checks.append(dict(isotype=ty,visible_negative_diagonal_obstruction_index=row,
                           visible_negative_diagonal=k,individual_graph_rank=6,
                           offimage_pattern=entries(T),
                           offimage_pattern_determinant=str(T.domain.to_sympy(T.det()))))
    assert graphs[0].vstack(graphs[1]).rank()==10
    rec=dict(schema='p05-total-rank-four-exact-graph-budgets-v1',
             source_three_closeout_sha256=clh,source_probe_square_sha256=bh,
             source_graph_atlas_sha256=fh,source=refs,checks=checks,
             visible_negative_semidefinite_excluded_independent_of_invisible_block=True,
             sixteen_square_rank_formula='14-3*r+2*s+t',
             sixteen_square_sign_formula='(9-3*p+s+a,5-3*n+s+b)',
             visible_rank_two=dict(original_rank_budget=1,required_original_graph_rank=0,
                 offimage_rank=1,offimage_direction_in_each_active_pair_graph_kernel=True,
                 if_both_pairs_active='escape vector lies in TN independent of the supported visible plane'),
             visible_rank_three=dict(offimage_rank=0,invisible_schur_rank=1,
                 active_pair_probe_tail_rank=3,active_pair_remaining_rank_budget=1,
                 active_pair_forces_original_graph_zero_and_corrected_core_rank_at_most_one=True,
                 visible_inertia_one_positive_two_negative_with_negative_remainder='excluded by fixed negative exterior evaluation',
                 both_pairs_active_force_TN=True),
             visible_rank_four=dict(offimage_rank=0,invisible_schur_rank=0,twenty_two_budget=7,
                 augmented_mismatch_rank_upper=3,at_augmented_rank_three_core_cap=1),
             scope='necessary exact case split and local rank/inertia budgets; not a fourth-rank candidate or exclusion')
    out=(json.dumps(rec,indent=2)+'\n').encode()
    a.out.write_bytes(out);print(sha256(out).hexdigest())


if __name__=='__main__':
    main()
