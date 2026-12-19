"""Check the scope bridge from total to compressed rank and pin the rank-three case split."""
import json
from p05_doublet_carrier_spin4_complement_extended16 import bind,TYPES
from p05_doublet_carrier_spin4_returns import read


def main():
    sf,_,_,_=bind()
    tr,th=read('p05_doublet_carrier_spin4_complement_joint_transfer-20261202.json')
    data,mh=read('p05_doublet_carrier_spin4_complement_joint_transfer_matrix-20261202.json',
                 tr['witness_matrix_sha256'])
    I={0,1,18,19}
    cases=[]
    for side,ty in zip(sf,TYPES):
        rows=set(side['rows']); assert len(rows)==16
        counts=[0,0,0]
        blocks=data['blocks'][ty]
        for ij,col,_ in blocks['transfer']:
            h=data['selected_high_rows'][col]
            if h<296: continue
            t,v=divmod(h-296,20); assert 0<=t<20
            i,j=divmod(ij,30)
            hit=(i in rows)+(j in rows)
            if hit==2:
                assert t not in I and v not in I
                counts[0]+=1
            if hit==1:
                assert (t in I)!=(v in I)
                counts[1+(i not in rows)]+=1
        assert counts[0]>0 and counts[1:]==[288,288]
        assert side['Si'].rank()==14
        cases.append(dict(side=ty,visible_square_terms=counts[0],
                          mixed_rectangle_terms=counts[1:],baseline_detector_rank=14))
    names=['p05_doublet_carrier_spin4_complement_graph_core_no',
           'p05_doublet_carrier_spin4_complement_outer_rankone_no',
           'p05_doublet_carrier_rank3_joint_outer_no',
           'p05_doublet_carrier_rank3_partner_line_audit',
           'p05_doublet_carrier_rank3_double_zero_closed',
           'p05_doublet_carrier_rank3_middle_zero_line_atlas',
           'p05_doublet_carrier_rank3_middle_zero_lift_no',
           'p05_doublet_carrier_rank3_one_side_tn_intersection',
           'six-rank-three-signed-outer-middle-no',
           'p05_doublet_carrier_rank3_nonzero_middle_outer_two_no']
    receipts={name:read(name+'-20261202.json')[1] for name in names}
    print(json.dumps(dict(scope='fixed c=0, fixed returns, two rank-nine tensor caps',
                          excluded_total_H33_ranks=[0,1,2,3],support=cases,
                          transfer_hashes=[th,mh],case_receipts=receipts),indent=2))


if __name__=='__main__': main()
