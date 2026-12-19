"""Exclude outer projection rank three on the common-middle kernel for the mixed graph pairs."""
from itertools import combinations
import json
import sympy as s
from p05_doublet_carrier_spin4_complement_extended16 import bind,mf
from p05_doublet_carrier_spin4_returns import da,read

def main():
    a,ah=read('p05_doublet_carrier_rank3_low_mismatch_atlas-20261202.json',
              '5fc1aac3b3b4955a564d1d19f5376d439b73bed8ab7281f04026440a8c8ac59e')
    b,bh=read('p05_doublet_carrier_rank3_middle_zero_line_atlas-20261202.json',
              'e7238232554ac4ddacffda21127a6e83bdf8ef973ebfddafafc419ef883ee9ab')
    c,ch=read('p05_doublet_carrier_rank3_cross_pencil_matrix-20261202.json',
              '1fb67f5a2a54c82559d23c748ca9128818185865b7e38fe03ab13c9e687b563c')
    G=mf(16,16,a['coframe_inverse']); sf,_,_,_=bind()
    x,y=s.symbols('x y'); Z=s.diag(s.Matrix([[x,y]]),s.Matrix([[x,y]]))
    maps=[(G*mf(16,4,r['middle_to_outer_probe_map'])).to_Matrix() for r in b['mixed_mismatch_cases']]
    assert maps[0].row_join(maps[1])[[0,1,2,3,12,13,14,15],:].rank()==8
    cases=[]
    for i,(side,f,d) in enumerate(zip(sf,maps,c['individual'])):
        j=1-i
        own=[2*i,2*i+1,12+2*i,13+2*i]; other=[2*j,2*j+1,12+2*j,13+2*j]
        F=f[own,:]; R=-Z*f[other,:]*F.inv()
        E=s.zeros(2,16)
        for k in range(4):
            E[:,own[k]]=R[:,k]; E[:,other[k]]=Z[:,k]
        assert (E*f).applyfunc(s.expand)==s.zeros(2,4)
        base=mf(16,6,d['base_cross_probes']).extract(range(14),[0,1])
        probes=mf(14,6,d['chiral_free_probes'])
        for m in d['visible_invisible_factor_coefficients']:
            C=mf(3,14,m)*probes
            assert C.extract([0,2],[0,1]).is_zero_matrix and C.extract([1],range(2,6)).is_zero_matrix
        graph=(G*mf(16,6,d['mismatch_adjoint_join'])).to_Matrix()
        graphrows=s.Matrix.vstack(*(E*graph[:,k:k+2] for k in (0,4)))
        Ms=[(G*da(side['K'][k].extract(range(14),range(2,18)))*side['Si']*base).to_Matrix() for k in (0,2)]
        assert all(not any(m[4:12,:]) for m in Ms)
        raw=s.Matrix.vstack(*(E*m for m in Ms))
        M=graphrows.row_join(raw)
        basis=s.zeros(6,16)
        for l,k in enumerate(own):basis[l,k]=1
        for l,k in enumerate(other):basis[4:,k]=Z[:,l]
        Bpartner=basis*maps[j]
        assert Bpartner[:4,:].det()!=0
        def stack(E):
            return s.Matrix.vstack(*[(E*graph[:,k:k+2]).row_join(E*m) for k,m in zip((0,4),Ms)])
        Mk=stack(E)
        det=s.factor(Mk.det(method='domain-ge'))
        assert det.subs({x:0,y:1})!=0
        ypol=s.Poly(det.subs(x,1),y).monic()
        Kpart=s.Matrix.hstack(-Bpartner[4:,:]*Bpartner[:4,:].inv(),s.eye(2))*basis
        D0,D1=stack(Kpart[:1,:]),stack(Kpart[1:,:])
        assert (Kpart*maps[j]).applyfunc(s.expand).is_zero_matrix
        adj=Mk.adjugate().subs(x,1)
        D0=D0.subs(x,1);D1=D1.subs(x,1)
        constraints=s.Matrix.hstack((D0*adj).reshape(8,1),(D1*adj).reshape(8,1))
        assert ypol.degree()==4
        p0=ypol
        cert=[]
        for rows in combinations(range(8),2):
            minor=s.Poly(constraints[list(rows),:].det(),y,domain=s.QQ_I)
            m=minor.rem(ypol)
            p1=p0.gcd(m)
            if p1.degree()<p0.degree():
                cert.append(dict(rows=rows, remainder=str(m.as_expr())))
            p0=p1
            if p0.is_one:break
        assert p0.is_one
        cases.append(dict(side=d["isotype"], first_six_to_four_pivot=str(F.det()),
                          partner_six_to_four_pivot=str(Bpartner[:4,:].det()),
                          graph_infinity=str(det.subs({x:0,y:1})), graph_quartic=str(ypol.as_expr()),
                          reducing_minors=cert, final_gcd=str(p0.as_expr())))
    print(json.dumps(dict(inputs=[ah,bh,ch],cases=cases,
                     scope="mixed original graph ranks, common middle rank one, physical outer rank three on its kernel"),indent=2))
if __name__=="__main__":main()
