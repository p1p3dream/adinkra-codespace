#!/usr/bin/env python3
"""Seal exact high-frame rank and a coded actual H1 Clifford lower bound."""
import argparse
import hashlib
import json
from pathlib import Path

from run_g27_cartan_stonkbot import publish


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('directory',type=Path)
    a=ap.parse_args()
    d=a.directory
    names=['frozen-null-g25-H1-formal-Tb-lift-staged.json','frozen-null-g25-H1-formal-Tb-lift-GPU-ranks.json',
           'frozen-null-g25-high-Tb-rank-lower-bound.json']
    stage,gpu,high=(json.loads((d/n).read_bytes()) for n in names)
    assert stage['prime']==gpu['prime']==257 and stage['inputs']==gpu['inputs']
    assert len(stage['blocks'])==len(gpu['blocks'])==len(stage['literal_high_frame'])==16
    High=stage['literal_high_frame']
    assert all(x['integer_basis_sha256'] for x in High)
    h_rank=sum(x['rows']-x['lifted_modular_defect'] for x in High)
    assert h_rank==high['modular_formal_rank_H3_T_b']==8840
    assert sum(x['lifted_modular_defect'] for x in High)==2320
    conditional={}
    for x,y in zip(stage['blocks'],gpu['blocks'],strict=True):
        assert x['doubled_weight']==y['doubled_weight']
        assert x['residue_matrix_sha256']==y['residue_matrix_sha256']
        t=x['doubled_weight'][1]
        conditional[t]=y['rank_lower_bound']-x['head_rows']
    assert len(conditional)==16 and sum(conditional.values())==23744
    target=2320
    # Two derivative labels collide on a single fock input iff they are
    # the same mode. Keeping one member of every XOR pair makes the
    # output labels (high cokernel XOR sector, fock mode) injective.
    def labels(group):
        return [(t^d^stage['tag_offset'],d//2) for t in group for d in range(16)]
    eligible=[list(range(s,16,2)) for s in (0,1)]
    for grp in eligible:
        y=labels(grp)
        assert len(set(y))==len(y)
    selected=max(eligible,key=lambda y:sum(conditional[t] for t in y))
    one=sum(conditional[t] for t in selected)
    # Boolean affine functions on 3-space give 16 even weight words
    # at minimum Hamming distance four. Their odd translate has the
    # same property; the two sets' one-step outputs have opposite parity.
    even=[sum((c^((j&k).bit_count()&1))<<j for j in range(8)) for k in range(8) for c in (0,1)]
    states=even+[z^1 for z in even]
    neigh=[x^(1<<j) for x in states for j in range(8)]
    assert len(set(neigh))==len(neigh)==256
    g=one*len(states)
    total=g+high['joint_rank_lower_bound_including_all_metric_Cprime_and_H3_T_b']
    out={'schema':'11d-frozen-null-grade25-formal-Tb-and-coded-Fock-lower-v1','prime':257,
         'exact_high_frame_T_b_rank_per_active_coefficient':h_rank,
         'exact_high_frame_integer_left_kernel_dimension':2320,
         'formal_conditioned_rank_lower_bound':sum(conditional.values()),
         'formal_total_defect_coordinates':target*16,
         'selected_XOR_sectors':selected,'one_fock_conditional_lower_bound':one,
         'fock_states_with_pairwise_disjoint_one_step_output_sets':states,
         'new_actual_T_b_rank_lower_bound':g,
         'joint_grade25_ordinary_curvature_rank_lower_bound':total,
         'unfilled_T_b_target_rows_after_this_lower_bound':target*256-g,
         'inputs':{x:hashlib.sha256((d/x).read_bytes()).hexdigest() for x in names},
         'scope':'One minimal active Clifford column at pinned nonzero null p. No U rank or characteristic-zero upper bound on the joined H1/H3 response.'}
    publish(d/'frozen-null-g25-formal-Tb-and-coded-Fock-lower-bound.json',out)
    print(h_rank,len(states),g,total)


if __name__=='__main__':
    main()
