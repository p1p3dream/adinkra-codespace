"""Full-visible rank four mixed mismatch: pin the TN pair from the probe line."""
import argparse
from functools import reduce
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

from p05_doublet_carrier_spin4_complement_extended16 import entries, mf
from p05_doublet_carrier_spin4_returns import read
from p05_doublet_gauge_spin32 import s
from p05_six_silent_one_form_exact import dm


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    r,rh=read('p05_doublet_carrier_rank3_low_mismatch_atlas-20261202.json',
             '5fc1aac3b3b4955a564d1d19f5376d439b73bed8ab7281f04026440a8c8ac59e')
    b,bh=read('p05_doublet_carrier_rank3_middle_zero_line_atlas-20261202.json',
             'e7238232554ac4ddacffda21127a6e83bdf8ef973ebfddafafc419ef883ee9ab')
    z,zh=read('p05_doublet_carrier_rank3_tn_no_zero_escape-20261202.json',
             '944da58d4f8b5afccd6321b796ba673a223e4b7d1aecd9769c40104e5d1a656f')
    Gi=mf(16,16,r['coframe_inverse'])
    t=s.Symbol('t')
    pol=lambda z:s.Poly(z,t,domain=s.QQ_I)
    cases=[]
    for i,d in enumerate(b['mixed_mismatch_cases']):
        A,B=[mf(6,4,m) for m in z['cases'][i]['outer_maps']]
        H=A.hstack(B)
        assert H.rank()==6
        K=H.nullspace(divide_last=True).transpose().to_Matrix()
        M=(Gi*mf(16,4,d['middle_to_outer_probe_map'])).to_Matrix()
        At=M[2*i:2*i+2,:]
        Dt=M[12+2*i:14+2*i,:]
        E=(s.Matrix([[1,t]])*At).col_join(s.Matrix([[1,t]])*Dt)
        C=(s.diag(E,E)*K).applyfunc(s.expand)
        forms=[(rr,pol(C.extract(rr,[0,1]).det(method='domain-ge'))) for rr in combinations(range(4),2)]
        g=pol(0); used=[];bez=[]
        for rr,f in forms:
            if f.is_zero:
                continue
            if g.is_zero:
                g=f.monic();bez=[pol(1/f.LC())]
            else:
                v,w,h0=g.gcdex(f)
                if h0.degree()==g.degree():
                    continue
                g=h0;bez=[v*z for z in bez]+[w]
            used.append((rr,f))
            if g.is_one:
                break
        assert g.is_one and sum((u*f for u,(_,f) in zip(bez,used)),pol(0)).is_one
        inf=dm(C.applyfunc(lambda z:z.coeff(t,1)))
        assert inf.rank()==2
        cases.append(dict(rank_one_side=d['isotype'],probe_slot_A=entries(dm(At)),probe_slot_D=entries(dm(Dt)),
                          kernel_of_joined_TN_maps=entries(dm(K)),
                          projected_pair_constraints=[
                              dict(rows=rr,minor=list(map(str,f.all_coeffs())),
                                   bezout=list(map(str,u.all_coeffs()))) for u,(rr,f) in zip(bez,used)],
                          infinity_constraint_matrix=entries(inf),infinity_rank=2))
    out=dict(schema='p05-rank-four-mixed-original-mismatch-TN-plane-v1',
             graph_atlas_sha256=rh,rank_three_probe_lines_sha256=bh,tn_probe_maps_sha256=zh,
             cases=cases,conclusion='At full rank four, (0,1)/(1,0) with outer projection rank 2 fixes the two-plane in TN uniquely for each original rank-one graph line. This is a necessary compatibility condition, not a candidate.',
             scope='does not test outer projection rank one or impose metric, partner core or remaining square conditions')
    b=(json.dumps(out,indent=2)+'\n').encode();a.out.write_bytes(b);print(sha256(b).hexdigest())


if __name__=='__main__':
    main()
