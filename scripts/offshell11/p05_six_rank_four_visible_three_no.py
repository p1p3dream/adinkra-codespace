"""Active rank-one invisible remainder: exact TN probe pencil for a visible three-plane."""
import json
import sympy as s
from p05_doublet_carrier_spin4_complement_extended16 import mf
from p05_doublet_carrier_spin4_returns import read

def main():
    split,sh=read('p05_doublet_carrier_rank3_tn_cross_split-20261202.json',
                  'e5bf17b8d56422dea7ab1ec7c9e292b9a2bb807debdf7326ee7043bcbff20ffa')
    tn,th=read('p05_doublet_carrier_rank3_tn_no_zero_escape-20261202.json',
               '944da58d4f8b5afccd6321b796ba673a223e4b7d1aecd9769c40104e5d1a656f')
    t=s.symbols('t'); x,y=s.symbols('x y')
    cases=[]
    for case,raw in zip(tn['cases'],split['sides']):
        W=[mf(3,6,k).to_Matrix() for k in raw['invisible_coefficients_before_metric_weights']]
        E=x*W[0]+y*W[1]
        E=s.diag(s.Rational(1,4),s.Rational(1,2),s.Rational(1,4))*E
        pairs=s.diag(*([s.Matrix([[x,y]])]*3))
        S=E[:,[0,2,4]].applyfunc(lambda k:s.cancel(k/x))
        assert S.det() and not S.free_symbols and S*pairs==E
        G=[mf(6,6,k).to_Matrix() for k in raw['unit_return_blocks']]
        Z=2*s.I*G[1][:,:2]
        maps=[]
        for j in (0,2):
            M=G[j][:,2:] + Z*s.Matrix.vstack(W[0][j,2:],W[1][j,2:])/4
            assert M==mf(6,4,case['outer_maps'][j//2]).to_Matrix()
            maps.append(M)
        pencil=s.Matrix.hstack(*[M[:,b:b+2]*s.Matrix([1,t]) for M in maps for b in (0,2)])
        rows=[[0,1,2,3],[0,1,2,4]]
        polys=[s.Poly(pencil[ix,:].det(method='domain-ge'),t,domain=s.QQ_I) for ix in rows]
        a,b,g=polys[0].gcdex(polys[1])
        assert g.is_one and (a*polys[0]+b*polys[1]).is_one
        inf=pencil.diff(t)
        rr=list(inf.T.rref()[1]); det=inf[rr,:].det()
        assert len(rr)==4 and det
        cases.append(dict(side=case['isotype'],channel_basis_det=str(S.det()),rows=rows,
                          minors=[str(k.as_expr()) for k in polys],bezout=[str(k.as_expr()) for k in (a,b)],
                          infinity_rows=rr,infinity_det=str(det)))
    print(json.dumps(dict(inputs=[sh,th],scope='total H33 rank four, visible compression rank three, fixed c=0 returns',
                          cases=cases),indent=2))

if __name__=='__main__': main()
