"""Rank-two projections in both physical slots: pin the graph and exclude its quadratic factor."""
from itertools import combinations
import json
import sympy as s
from p05_doublet_carrier_spin4_complement_extended16 import bind,mf
from p05_doublet_carrier_spin4_returns import da,read

def main(rational_test=None):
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
    _,prev=read("p05_doublet_carrier_rank4_mixed_partner_response_two-20261202.json","5ea9d4e2f9e1f857b84348c9e9bd1a57f532d351e99948e73a313b5125b1b4cf")
    cases=[]
    for i,(side,f,d) in enumerate(zip(sf,maps,c['individual'])):
        j=1-i
        own=[2*i,2*i+1,12+2*i,13+2*i]; other=[2*j,2*j+1,12+2*j,13+2*j]
        F=f[own,:]; R=-Z*f[other,:]*F.inv()
        E=s.zeros(2,16)
        for k in range(4):
            E[:,own[k]]=R[:,k]; E[:,other[k]]=Z[:,k]
        assert (E*f).applyfunc(s.expand)==s.zeros(2,4)
        sl=[list(range(4)),list(range(12,16))]; p,q=s.symbols("p q")
        k=s.Matrix([[p,q]])*E
        Ms=[(G*da(side['K'][ch0].extract(range(14),range(2,18)))*side['Si']*mf(16,6,d['base_cross_probes']).extract(range(14),[0,1])).to_Matrix() for ch0 in (0,2)]
        graph=(G*mf(16,6,d['mismatch_adjoint_join'])).to_Matrix()
        T=[]; S=[]; vals=[]
        for slot in (0,1):
            U=s.eye(16)[own[2*slot:2*slot+2],:].col_join(s.Matrix([[x,y]])*s.eye(16)[other[2*slot:2*slot+2],:])
            M=graph[:,4*slot:4*slot+2].row_join(Ms[slot])
            S.append(U); T.append(U*M); vals.append(k[:,sl[slot]]*M[sl[slot],:])
        M=s.Matrix([T[h].col_join(vals[1-h]).det(method='domain-ge') for h in (0,1)]).jacobian([p,q]).applyfunc(s.factor)
        polynomial=s.Poly(M.det().subs(x,1),y,domain=s.QQ_I)
        fac=polynomial.factor_list()[1]
        rational=sorted(str(-z.nth(0)/z.nth(1)) for z,e in fac if e==1 and z.degree()==1)
        assert rational==sorted(["17007/5275","-5267/19433"]) and polynomial.degree()==4
        g2=next(z.monic() for z,e in fac if z.degree()==2 and e==1)
        assert g2.is_irreducible
        if rational_test is not None:
            cases.extend(rational_test(i, d["isotype"], rational, (x,y), (p,q), M, T, S, E, vals, f, maps[j]))
            continue
        from sympy.polys.matrices import DomainMatrix as DM
        prime,u,ii=101,10,10
        assert s.isprime(prime) and ii**2%prime==prime-1 and s.Rational(g2.eval(u)).p%prime==0 and s.Rational(g2.eval(u)).q%prime!=0
        def red(z):
            if hasattr(z,'subs'): z=z.subs({x:1,y:u})
            aa,bb=s.sympify(z).as_real_imag()
            return (int(aa.p)*pow(int(aa.q),-1,prime)+ii*int(bb.p)*pow(int(bb.q),-1,prime))%prime
        g=M.applyfunc(red);B=[z.applyfunc(red) for z in T];C=[z.applyfunc(red) for z in S]; ff=f.applyfunc(red); gg=maps[j].applyfunc(red)
        def null(z):return DM.from_Matrix(z).convert_to(s.GF(prime)).nullspace().to_Matrix()
        uv=null(g); assert uv.rows==1
        kk=(uv*E.applyfunc(red))%prime
        pts=[]
        for h0 in (0,1):
            n=null(B[1-h0]);assert n.rows==1
            vals0=null((B[h0]*n.T).T)*C[h0]
            assert vals0.rows==2
            pts.append(vals0)
        U=pts[0].col_join(pts[1])%prime
        v0=DM.from_Matrix(kk.col_join(U).T).convert_to(s.GF(prime)).rref()[1]
        assert len(v0)==4 and v0[0]==0
        V=s.Matrix([s.symbols('z:3')])*U[[j-1 for j in v0[1:]],:]; zvar=s.symbols('z:3')
        h=V*ff; stack=h.col_join(kk*gg).col_join(V*gg)
        tn,_=read('p05_doublet_carrier_rank3_tn_no_zero_escape-20261202.json')
        A,B0=[mf(6,4,a).to_Matrix() for a in tn['cases'][i]['outer_maps']]
        nt=null(A.row_join(B0).applyfunc(red)).T
        eq=[(h*nt[:4,:]).col_join(h*nt[4:,:]).det()]+[stack[:,ids].det(method='domain-ge') for ids in combinations(range(4),3)]
        polys=[s.Poly(w*z,*zvar,modulus=prime) for w in eq for z in zvar]; mon=sorted(s.polys.monomials.itermonomials(zvar,3,3),key=str)
        table=s.Matrix([[p0.coeff_monomial(m) for m in mon] for p0 in polys])
        piv=DM.from_Matrix(table.T).convert_to(s.GF(prime)).rref()[1]
        assert len(piv)==len(mon)==10
        det_minor=int(DM.from_Matrix(table[list(piv),:]).convert_to(s.GF(prime)).det())%prime
        assert det_minor
        cases.append(dict(rank_two_side=d["isotype"],rational_graph_values=rational,quadratic=str(g2.as_expr()),
                          determinant_factorization=str(s.factor(M.det())),prime=prime,graph_image=u,i_image=ii,
                          basis_rows=v0,selected_rows=piv,cubic_minor=det_minor))
    if rational_test is not None:
        return cases
    print(json.dumps(dict(inputs=[ah,bh,ch,prev],cases=cases,scope="both physical slots of mixed outer plane have rank two; exceptional rational graph values not decided"),indent=2))
if __name__=="__main__":main()
