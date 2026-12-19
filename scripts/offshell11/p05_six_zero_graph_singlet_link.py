"""Singlet signature and invisible-row coupling forced by a positive rank-three metric at t=2."""
import argparse
import json
from hashlib import sha256
from pathlib import Path
import sympy as s
from p05_doublet_carrier_spin4_complement_extended16 import mf,entries
from p05_doublet_carrier_spin4_returns import read
from p05_doublet_uncontracted_active_dual_star import inertia


def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--out',type=Path,required=True)
    args=ap.parse_args()
    req,h=read('six-zero-graph-required-escape-20261202.json','d672df5d753bc485c1e9c44ff6c95686c950409d36b6954a4f03e4f206e3b6e5')
    sg,sh=read('six-rank-three-zero-middle-sign-20261202.json','ab03fe7224b1129cad9c3a271cfde85e3b0751031c33a96d35094923972c0f9e')
    q,qh=read('p05_doublet_carrier_spin4_complement_joint_transfer-20261202.json','2b95cc39f83be665f4a7abf886c886ad931dad9430c32491e5b4500cc96ff1b5')
    m,mh=read('p05_doublet_carrier_spin4_complement_joint_transfer_matrix-20261202.json',q['witness_matrix_sha256'])
    sp,sph=read('p05_doublet_carrier_spin4_complement_signed_joint-20261202.json','0b191f5ae13610f83c46e561c3ec6c0e47d01a409eb9d686ed2e8e25ed06dcd4')
    alloc,ah=read('p05_doublet_carrier_spin4_complement_signed_joint_allocations-20261202.json',sp['filtered_allocations_sha256'])
    roster=alloc['rosters'][0];assert roster['roster_multiplicities']==[21,9,19,4,9,7,4]
    rows=[v for v,pmin,nmin in roster['allocations_with_min_H33_indices'] if v[1]==v[4]==2 and pmin<=3<=v[5] and nmin==0]
    assert rows and all(v[0]>=20 for v in rows)
    b=m['blocks']['1,1'];rr=[0,1,18,19]
    A=mf(20,20,b['base']).extract(rr,rr)
    assert inertia(A)['inertia']==[1,3,0]
    for ii in ([0,1],[2,3]):
        assert inertia(A.extract(ii,ii))['inertia']==[1,1,0]
    actual={}
    for ij,c,w in b['transfer']:
        i,j=divmod(ij,20);c=m['selected_high_rows'][c]
        if i in rr and j in rr and not 288<=c<296:
            actual[i,j]=[c,w]
    expect={}
    for i in range(2):
        for j in range(2):
            expect[i,18+j]=[296+20*(18+i)+j,'576']
            expect[18+j,i]=[296+20*j+18+i,'576']
    assert actual==expect
    out=dict(escape_receipt=h,sign_receipt=sh,joint_receipt=qh,transfer_matrix=mh,shared_allocations=ah,
             tensor_inertia=[2,7],required_singlet_capacity=[20,1],singlet_rows=rr,base=entries(A),
             singlet_baseline_inertia=[1,3,0],fixed_diagonal_block_inertias=[[1,1,0],[1,1,0]],
             cross_correction='576 H33[18:20,0:2] in upper-right block plus its adjoint',
             scope='For (0,0), t=2 and positive definite rank-three metric, the physical invisible-invisible 2x2 subblock must be invertible. Its actual value must give PSD Schur complement on the four singlet coordinates. Not sufficient.')
    blob=(json.dumps(out,indent=2)+'\n').encode();args.out.write_bytes(blob);print(sha256(blob).hexdigest())


if __name__=='__main__':main()
