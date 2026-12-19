"""Exclude a two-plane in the common zero-graph kernel on any rank-one side."""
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
    v,vh=read('p05_doublet_carrier_rank3_probe_augmented_floor-20261202.json',
              '5c4f948c37754254d005bfa3b7204686ab7cbc082a0b2618e7d723e6ffc4f910')
    u,uh=read('p05_doublet_carrier_rank3_t0_mixed_mismatch-20261202.json',
              '8e263555ef0a1940d40d6987df636683383bd080f3a2f6f277fe87b776bf13b2')
    tn,th=read('p05_doublet_carrier_rank3_double_zero_closed-20261202.json',
              '486aa6d764d7cd066c5e44edae0184b20a9b3c518b03ea5d1e812b4e482f4cde')
    m,mh=read('p05_doublet_carrier_rank3_tn_no_zero_escape-20261202.json',
              '944da58d4f8b5afccd6321b796ba673a223e4b7d1aecd9769c40104e5d1a656f')
    cases=[]
    for k,d in enumerate(m['cases']):
        A,B=[mf(6,4,z) for z in d['outer_maps']]
        x,y=[mf(4,2,z) for z in d['intersection_preimage_basis']]
        assert A.rank()==B.rank()==4 and A.hstack(B).rank()==6
        assert A*x==B*y and x.hstack(y).rank()==4
        assert x.hstack(y).det()
        cases.append(dict(isotype=d['isotype'],outer_input_intersection_dimension=2,
                          preimage_join=entries(x.hstack(y)),preimage_join_rank=4))
    out=dict(schema='p05-rank-three-tn-two-plane-obstruction-v1',
             source_augmented_floor_sha256=vh,source_t0_slot_exclusion_sha256=uh,
             source_zero_chart_sha256=th,source_outer_probe_incidence_sha256=mh,cases=cases,
             universal_tn_two_plane_probe_floor=2,
             any_rank_one_side_requires_common_tn_intersection_dimension_at_most=1,
             mixed_mismatch_consequence='two nonzero outer slots have independent source covectors, for any core rank',
             mixed_mismatch_rank_one_t0='excluded in both orientations',
             scope='fixed c=0 rank three; eliminates t=0 on the s=1 side only for (0,1)/(1,0), not t=1,2 or all (1,1)')
    b=(json.dumps(out,indent=2)+'\n').encode(); a.out.write_bytes(b)
    print(sha256(b).hexdigest())


if __name__=='__main__':
    main()
