"""Complete exact graph-only atlas for the remaining rank-three mismatch pairs."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

from p05_doublet_carrier_spin4_complement_extended16 import entries, mf
from p05_doublet_carrier_spin4_returns import read, zeros
from p05_doublet_gauge_spin32 import eye, s
from p05_six_silent_one_form_exact import dm


def selector(r):
    return dm(s.SparseMatrix(16,len(r),{(j,i):1 for i,j in enumerate(r)}))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    r,h=read('p05_doublet_carrier_rank3_cross_pencil-20261202.json',
             '0ee7b10fbb2fe3ddd1b3070289f52cfe4ee15855f0082eec4013cf9e98bf4021')
    w,m=read('p05_doublet_carrier_rank3_cross_pencil_matrix-20261202.json',r['matrix_sha256'])
    q,qh=read('p05_doublet_carrier_rank3_partner_line_audit-20261202.json',
              '7d4949d2ab34a7b27d028ed639409bbede9b005c821967d95f918f7fbc23642c')
    dl,dr=[mf(16,6,z['mismatch_adjoint_join']) for z in w['individual']]
    O=[0,1,2,3,12,13,14,15]; I=list(range(4,12)); rows=list(range(16))
    ds=[(d.extract(rows,[0,1]),d.extract(rows,[2,3]),d.extract(rows,[4,5])) for d in (dl,dr)]
    for A,M,D in ds:
        assert A.extract(list(range(4,16)),[0,1]).is_zero_matrix
        assert M.extract(O,[0,1]).is_zero_matrix
        assert D.extract(list(range(12)),[0,1]).is_zero_matrix
    A0=ds[0][0].hstack(ds[1][0]); D0=ds[0][2].hstack(ds[1][2])
    assert A0.rank()==D0.rank()==4
    M0,M1=ds[0][1],ds[1][1]
    assert M0.rank()==M1.rank()==M0.hstack(M1).rank()==2
    p0=list(M0.transpose().rref(method='GJ')[1])
    mu=M0.extract(p0,[0,1]).inv()*M1.extract(p0,[0,1])
    assert M0*mu==M1 and mu.det()
    C=selector(sorted(set(I)-set(p0)))
    G=A0.hstack(M0,C,D0)
    assert G.shape==(16,16) and G.det()
    Gi=G.inv()
    assert Gi*dl==selector([0,1,4,5,12,13])
    midrot=zeros(4,2).vstack(mu,zeros(10,2))
    assert Gi*dr==selector([2,3]).hstack(midrot,selector([14,15]))
    # Each rank-one line is parameterized by (1,t), plus the (0,1)
    # point. At (1,1), equality of middle lines is tested after mu.
    assert (Gi*dl.hstack(dr)).rank()==10
    out=dict(schema='p05-rank-three-low-mismatch-atlas-v1',
            cross_pencil_sha256=h,cross_pencil_matrix_sha256=m,
            saturation_audit_sha256=qh,coframe=entries(G),coframe_inverse=entries(Gi),
            right_middle_change=entries(mu),coframe_order=['left_A_2','right_A_2','left_middle_2',
              'invisible_to_both_graphs_6','left_D_2','right_D_2'],
            rank_zero_line='zero',rank_one_line_patches=['(1,t)','(0,1)'],
            allowed_plane_ambient_dimensions=dict(s00=6,s01=8,s10=8,s11_equal_middle_line=11,s11_distinct_middle_lines=10),
            square_rank_formula='r=5+2s+rank(C restricted to ker L)',
            allowed_cross_escape_rank='if r<=9 and the full tensor cap is 9, b <= floor((9-r)/2)',
            scope='complete simultaneous graph chart; square cores, cross escape, and Schur still required')
    b=(json.dumps(out,indent=2)+'\n').encode()
    a.out.write_bytes(b);print(sha256(b).hexdigest())


if __name__=='__main__':
    main()
