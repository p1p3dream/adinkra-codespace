"""Exclude the two signed outer-rank-one branches by the unused middle probe columns."""
from itertools import combinations
import json
import sympy as s
from p05_doublet_carrier_spin4_complement_extended16 import bind,mf
from p05_doublet_carrier_spin4_returns import da,read

def main():
    _,sh=read('six-rank-three-aligned-probe-sign-20261202.json',
              '4bd73d592b0d8b0e7a870f2d115717032af0fc4aeee235413f8c48aad775b7dd')
    c,ch=read('p05_doublet_carrier_rank3_cross_pencil_matrix-20261202.json',
              '1fb67f5a2a54c82559d23c748ca9128818185865b7e38fe03ab13c9e687b563c')
    r,rh=read('p05_doublet_carrier_rank3_low_mismatch_atlas-20261202.json',
              '5fc1aac3b3b4955a564d1d19f5376d439b73bed8ab7281f04026440a8c8ac59e')
    z,zh=read('p05_doublet_carrier_rank3_tn_no_zero_escape-20261202.json',
              '944da58d4f8b5afccd6321b796ba673a223e4b7d1aecd9769c40104e5d1a656f')
    A,B=[mf(6,4,x) for x in z['cases'][0]['outer_maps']]
    N=A.hstack(B).nullspace(divide_last=True).transpose().to_Matrix()
    G=mf(16,16,r['coframe_inverse']); mu=mf(2,2,r['right_middle_change']).to_Matrix()
    sf,_,_,_=bind()
    x,y,p,q=s.symbols('x y p q')
    gl=s.Matrix([[x,y]]); gr=gl*mu
    raw=[];mid=[]
    for i,(side,case) in enumerate(zip(sf,c['individual'])):
        T=G*mf(16,6,case['mismatch_adjoint_join'])
        for j,base in [(0,0),(2,12)]:
            mat=T.to_Matrix()[:,2*j:2*j+2]
            target=s.zeros(16,2); target[base+2*i:base+2*i+2,:]=s.eye(2)
            assert mat==target
        K=[G*da(k.extract(range(14),range(2,18)))*side['Si']*mf(16,6,case['base_cross_probes']).extract(range(14),range(6))
           for k in side['K']]
        for d in case['visible_invisible_factor_coefficients']:
            inj=mf(3,14,d)*mf(14,6,case['chiral_free_probes'])
            assert inj.extract([0,2],[0,1]).is_zero_matrix and inj.extract([1],range(2,6)).is_zero_matrix
        def restrict(k,cols):
            M=K[k].to_Matrix()[:,cols]
            return s.Matrix.vstack(*[g*M[b:b+2,:] for b,g in [(0,gl),(2,gr),(12,gl),(14,gr)]])
        assert K[1].extract(range(4,12),range(2,6)).is_zero_matrix
        assert all(K[j].extract(range(4,12),[0,1]).is_zero_matrix for j in (0,2))
        raw.append(restrict(1,[2,3,4,5]))
        mid.append([restrict(j,[0,1]) for j in (0,2)])
    P=s.Poly(q*(18216-39949*q+18216*q*q),q,domain=s.QQ_I).monic()
    cases=[]
    for eps in (1,-1):
        w=s.Matrix([[p,q,eps*q,eps*p]])
        h=w*raw[0]
        assert (w*raw[1]-eps*h).applyfunc(s.expand)==s.zeros(1,4)
        eq=[]
        for i in range(2):
            eq+=list(w[2+i]*(w*mid[i][0])-w[i]*(w*mid[i][1]))
        M=s.Matrix(eq).jacobian([x,y]).applyfunc(s.expand)
        assert (M*s.Matrix([x,y])-s.Matrix(eq)).applyfunc(s.expand)==s.zeros(4,1)
        minors=[M.extract(rr,[0,1]).det() for rr in combinations(range(4),2)]
        common=s.Poly(s.gcd_list(minors),p,q,domain=s.QQ_I).monic()
        assert common==s.Poly(p*q*(18216*p*p-39949*p*q+18216*q*q),p,q,domain=s.QQ_I).monic()
        def quad(row): return (row*N[:4,:]).col_join(row*N[4:,:]).det()
        # A nonzero first row determines the graph point; if this row were
        # zero at a quartic point, the test polynomial would vanish there too.
        probe=h.subs({x:M[0,1],y:-M[0,0]},simultaneous=True)
        T=s.Poly(quad(probe).subs(p,1),q,domain=s.QQ_I).rem(P)
        inverse=T.invert(P); assert (T*inverse).rem(P).is_one
        Mi=M.subs({p:0,q:1}); assert Mi.rank()==1
        g=Mi.nullspace()[0]
        inf=quad(h.subs({p:0,q:1,x:g[0],y:g[1]}))
        assert inf
        cases.append(dict(sign=eps,homogeneous_minor_gcd=str(common.as_expr()),
                          finite_tn_remainder=str(T.as_expr()),inverse=str(inverse.as_expr()),
                          infinity_tn_determinant=str(inf)))
    print(json.dumps(dict(source_hashes=[sh,ch,rh,zh],cases=cases),indent=2))

if __name__=='__main__': main()
