"""Exclude split outer planes in the fixed rank-four mixed graph strata."""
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
        sl0=[0,1,2,3]; sl2=[12,13,14,15]
        assert all(f[I,:].det()!=0 for I in (sl0,sl2))
        p,q=s.symbols("p q");u=s.Matrix([[p,q]])*E
        u0=u[:,sl0];u2=u[:,sl2];h=u0*f[sl0,:]
        zz,zh=read("p05_doublet_carrier_rank3_tn_no_zero_escape-20261202.json","944da58d4f8b5afccd6321b796ba673a223e4b7d1aecd9769c40104e5d1a656f")
        A,B=[mf(6,4,xx).to_Matrix() for xx in zz['cases'][i]['outer_maps']]
        N=s.Matrix.hstack(*A.row_join(B).nullspace()); D=(h*N[:4,:]).col_join(h*N[4:,:]).det()
        gs=maps[j];m=h.col_join(u0*gs[sl0,:]).col_join(u2*gs[sl2,:])
        eq=[D]+[m[:,k].det(method="domain-ge") for k in combinations(range(4),3)]
        patches=[]
        for xx in (1,0):
            for pp in (1,0):
                sub={x:xx,p:pp}
                if not xx:sub[y]=1
                if not pp:sub[q]=1
                var=([y] if xx else [])+([q] if pp else [])
                polys=[s.cancel(v.subs(sub)) for v in eq]
                red=s.groebner(polys,*var,domain=s.QQ_I) if var else polys
                if var: assert list(red)==[1]
                else: assert any(red)
                patches.append(dict(graph_infinity=not xx,kernel_amplitude_infinity=not pp,
                                    unit_ideal=True,corner_witness=None if var else str(next(z for z in red if z))))
        cases.append(dict(rank_two_side=d["isotype"],single_slot_determinants=[str(f[I,:].det()) for I in (sl0,sl2)],patches=patches))
    print(json.dumps(dict(inputs=[ah,bh,ch,zh],cases=cases,scope="mixed (1,2)/(2,1) with split physical outer two-plane on the common-middle kernel"),indent=2))

if __name__=="__main__":main()
