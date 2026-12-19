"""Exact signed spectator-support screen on the exterior chiral coordinates."""
import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

from p05_doublet_carrier_rank3_exterior_chiral import chiral_lift
from p05_doublet_carrier_spin4_complement_extended16 import entries, mf
from p05_doublet_carrier_spin4_complement_rank4 import flatten
from p05_doublet_carrier_spin4_returns import da, read
from p05_doublet_gauge_spin32 import eye, s
from p05_doublet_uncontracted_active_dual_star import inertia
from p05_six_silent_one_form_exact import dm


def control(Tr,ids):
    # A Bell positive direction and three negative directions, entirely in
    # the two spectator copies of the same internal two-plane.
    active=ids[0][:2]+ids[1][:2]
    X=dm(s.SparseMatrix(4,8,{(i,j):1 for i,j in enumerate(active)}))
    A=[X.extract(list(range(4)),sp) for sp in ids]
    assert X.rank()==4 and A[0].vstack(A[1]).rank()==2
    u=dm(s.Matrix([1,0,0,1]))
    G=(u*da(u)).scalarmul(2)-dm(eye(4))
    assert inertia(G)['inertia']==[1,3,0]
    rows=[]
    for sign,want in ((1,[1,3,8]),(-1,[3,1,8])):
        H=chiral_lift(X,G.scalarmul(sign))
        assert (Tr*flatten(H)).is_zero_matrix
        assert inertia(H)['inertia']==want
        rows.append(dict(inertia=want,chiral_lift=entries(H)))
    return dict(off_diagonal=entries(X),common_internal_support_rank=2,controls=rows)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    r,h=read('p05_doublet_carrier_rank3_exterior_chiral-20261202.json',
        '28a0480a8cd9cdf9dd72faf94a9d3c40c32d487c28df19e36c885598fb75cfd8')
    w,hw=read('p05_doublet_carrier_rank3_exterior_chiral_matrix-20261202.json',r['matrix_sha256'])
    rr,hr=read('p05_doublet_carrier_spin4_complement_rank4-20261202.json')
    tr,ht=read('p05_doublet_carrier_spin4_complement_rank4_matrix-20261202.json',rr['witness_matrix_sha256'])
    assert ht==r['trace_source_sha256']
    tests=[control(mf(16,144,tr['blocks'][side]['partial_trace_operator']),
                   w[i]['spectator_slices_on_bottom_eight']) for i,side in enumerate(('2,4','4,2'))]
    m,hm=read('p05_doublet_carrier_spin4_complement_signed_joint-20261202.json',
        '0b191f5ae13610f83c46e561c3ec6c0e47d01a409eb9d686ed2e8e25ed06dcd4')
    m0,hm0=read('p05_doublet_carrier_spin4_complement_signed_joint_allocations-20261202.json',
                 m['filtered_allocations_sha256'])
    data=m0['rosters'][0]
    assert data['roster_multiplicities']==[21,9,19,4,9,7,4]
    match,hs=read('six-rank-three-border-signs-20261202.json')
    assert match['source_allocation_sha256']==hm0
    count=[]
    for p in (1,2,3):
        n=3-p
        hist=Counter()
        for v,pmin,nmin in data['allocations_with_min_H33_indices']:
            if not (pmin<=p<=v[5] and nmin<=n<=7-v[5]):
                continue
            if all(v[i]==11-3*p and 9-v[i]==7-3*n for i in (1,4)):
                hist[(v[3],v[6])]+=1
        src=next(y for y in match['results'] if y['positive']==p)
        assert sum(hist.values())==src['counts_by_mismatch_pair']['(2, 2)']
        count.append(dict(signature=[p,n],double_saturated_total=sum(hist.values()),
                          both_chiral_capacities_balanced=hist[(2,2)]))
    assert [r['both_chiral_capacities_balanced'] for r in count]==[120,120,60]
    obj=dict(schema='p05-exterior-chiral-signed-support-v1',source_exterior_sha256=h,
            source_exterior_matrix_sha256=hw,trace_source_sha256=ht,
            source_allocation_sha256=hm0,border_signs_sha256=hs,
            semidefinite_chiral_capacity_requires_zero_cross=True,
            minority_capacity_one_and_cross_rank_ge_2_requires_common_internal_support_le_2=True,
            exact_rank_four_unbalanced_controls=tests,
            allocation_filter_scope='both sides saturated; both offdiagonal ranks >=2 and both internal support ranks >=3',
            counts=count)
    enc=(json.dumps(obj,indent=2)+'\n').encode()
    a.out.write_bytes(enc)
    print(sha256(enc).hexdigest())


if __name__=='__main__':
    main()
