"""Full-visible rank four: exclude zero common middle graph on an original rank-two side."""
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
        poly=lambda v:s.Poly(v,y,domain=s.QQ_I)
        use=[];weights=[];g=poly(0)
        for rr in combinations(range(4),3):
            for cc in combinations(range(4),3):
                m=poly(M.extract(rr,cc).det().subs(x,1))
                if m.is_zero: continue
                if not use:
                    g=m.monic();weights=[poly(1/m.LC())]
                else:
                    u,v,h=g.gcdex(m)
                    if h.degree()==g.degree(): continue
                    weights=[u*z for z in weights]+[v];g=h
                use.append((rr,cc,m))
                if g.is_one: break
            if g.is_one: break
        assert g.is_one and sum((z*m for z,(_,_,m) in zip(weights,use)),poly(0)).is_one
        inf=M.subs({x:0,y:1}).det(); assert inf
        cases.append(dict(side=d['isotype'],own_det=str(F.det()),infinity_det=str(inf),
            finite_bezout=[dict(rows=rr,columns=cc,minor=str(m.as_expr()),weight=str(w.as_expr()))
                           for (rr,cc,m),w in zip(use,weights)]))
    print(json.dumps(dict(inputs=[ah,bh,ch],cases=cases),indent=2))

if __name__=='__main__': main()
