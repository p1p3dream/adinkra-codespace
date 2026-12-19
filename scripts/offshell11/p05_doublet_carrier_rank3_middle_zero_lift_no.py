"""Exact field certificates excluding all eight common-middle-zero line pairs."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

from p05_doublet_carrier_spin4_complement_extended16 import mf
from p05_doublet_carrier_spin4_returns import read
from p05_doublet_gauge_spin32 import s


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    r,rh=read('p05_doublet_carrier_rank3_low_mismatch_atlas-20261202.json',
              '5fc1aac3b3b4955a564d1d19f5376d439b73bed8ab7281f04026440a8c8ac59e')
    w,wh=read('p05_doublet_carrier_rank3_middle_zero_line_atlas-20261202.json',
              'e7238232554ac4ddacffda21127a6e83bdf8ef973ebfddafafc419ef883ee9ab')
    z,zh=read('p05_doublet_carrier_rank3_tn_no_zero_escape-20261202.json',
              '944da58d4f8b5afccd6321b796ba673a223e4b7d1aecd9769c40104e5d1a656f')
    Gi=mf(16,16,r['coframe_inverse'])
    u=s.Symbol('u')
    poly=lambda v:s.Poly(v,u,domain=s.QQ_I)
    restore=lambda a:s.Poly.from_list([s.sympify(x) for x in a],gens=u,domain=s.QQ_I)
    ser=lambda a:list(map(str,a.all_coeffs()))
    R=restore(w['right_parameter'])
    cases=[]
    for name in ('aligned','independent'):
        P=restore(w[name+'_factor'])
        assert P.degree()==4 and P.is_irreducible
        reduce=lambda v:poly(v).rem(P).as_expr()
        v=R.rem(P).as_expr()
        maps=[]
        for d in w['mixed_mismatch_cases']:
            M=(Gi*mf(16,4,d['middle_to_outer_probe_map'])).to_Matrix()
            rows=[s.Matrix([[1,t]])*M[ix,:] for ix,t in
                  [([0,1],u),([2,3],v),([12,13],u),([14,15],v)]]
            maps.append(rows[0].col_join(rows[1]).col_join(rows[2]).col_join(rows[3]).applyfunc(reduce))
        ns=[]
        for i,M in enumerate(maps):
            assert reduce(M.det())==0
            adj=M.adjugate().applyfunc(reduce)
            row=next(adj[j,:] for j in range(4) if any(adj[j,:]))
            assert not any((row*M).applyfunc(reduce))
            ns.append((row*maps[1-i]).applyfunc(reduce))
        sides=[]
        for i,rho in enumerate(ns[::-1]):
            j=next(k for k in range(4) if rho[k])
            maps=[mf(6,4,m).to_Matrix() for m in z['cases'][i]['outer_maps']]
            C=[]
            for H in maps:
                C.extend([list(H[:,k]*rho[j]-H[:,j]*rho[k]) for k in range(4) if k!=j])
            A=[[poly(n).rem(P) for n in row] for row in C]
            original=[[ser(n) for n in row] for row in A]
            det=poly(1)
            for j2 in range(6):
                k=next(k for k in range(j2,6) if not A[k][j2].is_zero)
                if k!=j2:
                    A[k],A[j2]=A[j2],A[k]
                    det=-det
                lead=A[j2][j2]
                inv=lead.invert(P)
                det=(det*lead).rem(P)
                A[j2]=[(n*inv).rem(P) for n in A[j2]]
                for row in range(j2+1,6):
                    A[row]=[(n-A[row][j2]*m).rem(P) for n,m in zip(A[row],A[j2])]
            inv=det.invert(P)
            assert (det*inv).rem(P).is_one
            sides.append(dict(isotype=z['cases'][i]['isotype'],probe_line=[str(x) for x in rho],
                six_square=original,determinant=ser(det),inverse_mod_factor=ser(inv),rank_at_each_root=6))
        cases.append(dict(stratum=name,quartic=ser(P),sides=sides))
    rec=dict(schema='p05-rank-three-middle-zero-lifts-excluded-v1',graph_atlas_sha256=rh,
             finite_line_atlas_sha256=wh,tn_probe_maps_sha256=zh,cases=cases,
             conclusion='No rank-three (1,1) factor with zero common middle readout for fixed c=0, all core ranks and signatures.',
             remaining='(1,1) aligned lines with nonzero common middle readout only')
    b=(json.dumps(rec,indent=2)+'\n').encode();a.out.write_bytes(b)
    print(sha256(b).hexdigest())


if __name__=='__main__':
    main()
