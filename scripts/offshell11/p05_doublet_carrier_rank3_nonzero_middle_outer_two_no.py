"""Exact exclusion of outer projection rank two over ker m in the last rank-three chart."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

from p05_doublet_carrier_spin4_complement_extended16 import TYPES, bind, mf
from p05_doublet_carrier_spin4_returns import da, read
from p05_doublet_gauge_spin32 import s


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    c,ch=read('p05_doublet_carrier_rank3_low_mismatch_atlas-20261202.json',
              '5fc1aac3b3b4955a564d1d19f5376d439b73bed8ab7281f04026440a8c8ac59e')
    r,h=read('p05_doublet_carrier_rank3_middle_zero_line_atlas-20261202.json',
             'e7238232554ac4ddacffda21127a6e83bdf8ef973ebfddafafc419ef883ee9ab')
    cr,vh=read('p05_doublet_carrier_rank3_cross_pencil-20261202.json',r['cross_pencil_sha256'])
    w,wh=read('p05_doublet_carrier_rank3_cross_pencil_matrix-20261202.json',cr['matrix_sha256'])
    Gi=mf(16,16,c['coframe_inverse'])
    sf,_,_,refs=bind()
    u=s.symbols('u')
    pol=lambda z:s.Poly(z,u,domain=s.QQ_I)
    restore=lambda z:s.Poly.from_list([s.sympify(v) for v in z],gens=u,domain=s.QQ_I)
    ser=lambda z:list(map(str,z.all_coeffs()))
    P=restore(r['aligned_factor'])
    assert P.degree()==4 and P.is_irreducible
    v=restore(r['right_parameter']).rem(P).as_expr()
    rm=lambda a:pol(a).rem(P).as_expr()
    Q=s.zeros(4,16)
    for j,(ix,t) in enumerate([([0,1],u),([2,3],v),([12,13],u),([14,15],v)]):
        Q[j,ix[0]]=1
        Q[j,ix[1]]=t
    Q=(Q*Gi.to_Matrix()).applyfunc(rm)
    maps=[]
    for d in r['mixed_mismatch_cases']:
        maps.append((Q*mf(16,4,d['middle_to_outer_probe_map']).to_Matrix()).applyfunc(rm))
    vv=[]
    for M in maps:
        assert rm(M.det())==0
        J=M.adjugate().applyfunc(rm)
        z=next(J[j,:] for j in range(4) if any(J[j,:]))
        assert not any((z*M).applyfunc(rm))
        vv.append((z*Q).applyfunc(rm))
    outer=vv[0].col_join(vv[1])
    cases=[]
    for i,d in enumerate(sf):
        child=w['individual'][i]
        D=mf(16,6,child['mismatch_adjoint_join']).to_Matrix()
        B0=mf(16,6,child['base_cross_probes']).extract(list(range(14)),[0,1])
        J=mf(14,6,child['chiral_free_probes'])
        for x in child['visible_invisible_factor_coefficients']:
            assert (mf(3,14,x)*J).extract([0,2],[0,1]).is_zero_matrix
        mats=[]
        for a0 in (0,2):
            K=d['K'][a0].extract(list(range(14)),list(range(2,18)))
            T=da(K)*d['Si']*B0
            assert T.extract(list(range(4,12)),[0,1]).is_zero_matrix
            M=D[:,2*a0:2*a0+2].row_join(T.to_Matrix())
            mats.append((outer*M).applyfunc(rm))
        rank_check=mats[0].col_join(mats[1])
        pin=rank_check.extract([0,1,2],[0,2,3])
        det=pol(pin.det()).rem(P)
        iv=det.invert(P)
        assert (det*iv).rem(P).is_one
        cases.append(dict(isotype=TYPES[i],fixed_projection_matrix=[
            [ser(pol(x).rem(P)) for x in row] for row in rank_check.tolist()],
            minor_rows=[0,1,2],minor_columns=[0,2,3],determinant=ser(det),
            inverse_mod_quartic=ser(iv)))
    out=dict(schema='p05-aligned-nonzero-middle-outer-rank-two-excluded-v1',
             graph_atlas_sha256=ch,finite_line_atlas_sha256=h,cross_sha256=vh,cross_matrix_sha256=wh,
             source=refs,quartic=ser(P),cases=cases,
             conclusion='The outer projection of ker common middle covector cannot have rank two. Remaining branch has outer rank one.',
             scope='fixed c=0, rank three; holds before choosing any shared inverse metric or core rank')
    b=(json.dumps(out,indent=2)+'\n').encode(); a.out.write_bytes(b)
    print(sha256(b).hexdigest())


if __name__=='__main__':
    main()
