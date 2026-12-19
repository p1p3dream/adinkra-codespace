"""Exclude unequal TN middle-probe ranks in zero-middle (1,1), outer dimension two."""
from itertools import combinations
import json
import sympy as s
from p05_doublet_carrier_spin4_complement_extended16 import mf
from p05_doublet_carrier_spin4_returns import read

def main():
    a,ah=read('p05_doublet_carrier_rank4_visible_two_projected_no-20261202.json',
              'e1d5a4c74d5e31f6d988b38229b739bd3cb5d23d53fbfebc4f18333b280d965e')
    b,bh=read('p05_doublet_carrier_rank3_tn_no_zero_escape-20261202.json',
              '944da58d4f8b5afccd6321b796ba673a223e4b7d1aecd9769c40104e5d1a656f')
    c,ch=read('p05_doublet_carrier_rank3_tn_cross_split-20261202.json',
              'e5bf17b8d56422dea7ab1ec7c9e292b9a2bb807debdf7326ee7043bcbff20ffa')
    r,rh=read('p05_doublet_carrier_rank3_middle_zero_line_atlas-20261202.json',
              'e7238232554ac4ddacffda21127a6e83bdf8ef973ebfddafafc419ef883ee9ab')
    atl,gh=read('p05_doublet_carrier_rank3_low_mismatch_atlas-20261202.json',r['graph_atlas_sha256'])
    Gi=mf(16,16,atl['coframe_inverse'])
    Fs=[(Gi*mf(16,4,d['middle_to_outer_probe_map'])).extract([0,1,2,3,12,13,14,15],range(4))
        for d in r['mixed_mismatch_cases']]
    J=Fs[0].hstack(Fs[1]).inv().to_Matrix()
    n=mf(2,18,a['shared_parity_kernel_basis_quadratic_coefficients']).to_Matrix()
    t,p,q=s.symbols('t p q')
    Q=sum([n[:,6*j:6*j+6]*t**j for j in range(3)],s.zeros(2,6))
    prime,ii,u=1013,45,290
    assert s.isprime(prime) and ii**2%prime==prime-1
    def red(z):
        def rat(a):
            k,d=map(int,a.as_numer_denom());return k*pow(d,-1,prime)%prime
        a,b=s.sympify(z).as_real_imag();return (rat(a)+ii*rat(b))%prime
    result=[]
    for j,(d,e) in enumerate(zip(b['cases'],c['sides'])):
        AB=[mf(6,4,x).to_Matrix() for x in d['outer_maps']]
        C=[mf(3,6,case).to_Matrix() for case in e['invisible_coefficients_before_metric_weights']]
        L,M=[s.Matrix.vstack(C[0][i,2:],C[1][i,2:])/4 for i in (0,2)]
        S=s.Matrix([[L[0,0],L[0,2]],[M[0,0],M[0,2]]])
        assert S.det() and all(F==s.Matrix.hstack(*(S[i,k]*s.eye(2) for k in (0,1))) for i,F in enumerate((L,M)))
        assert (Q*AB[0]*s.diag(s.Matrix([1,t]),s.Matrix([1,t]))).applyfunc(s.expand)==s.zeros(2,2)
        assert (Q*AB[1]*s.diag(s.Matrix([1,t]),s.Matrix([1,t]))).applyfunc(s.expand)==s.zeros(2,2)
        def coefficients(frame,columns):
            v=s.Matrix([p,q])
            mats=[s.Matrix.vstack(*[(frame[i,:]*H)[:,columns] for H in AB]) for i in range(2)]
            polys=[s.Poly((R*v).row_join(S*v).det(),p,q,domain=s.QQ_I.poly_ring(t)) for R in mats]
            return s.Matrix([[f.coeff_monomial(m) for m in (p*p,p*q,q*q)] for f in polys])
        def syl(C):
            a,b=C.tolist()
            return s.Matrix([a+[0],[0]+a,b+[0],[0]+b]).det(method='domain-ge')
        co=coefficients(Q,[1,3])
        P=s.Poly(syl(co),t,domain=s.QQ_I).monic()
        assert P.degree()==4 and P.is_irreducible and red(P.eval(u))==0
        assert syl(coefficients(n[:,12:],[0,2]))!=0
        co_mod=co.subs(t,u).applyfunc(red)
        ray=co_mod[0,:].cross(co_mod[1,:])
        assert ray[0]%prime!=0
        z1=int(ray[1])*pow(int(ray[0]),-1,prime)%prime
        assert (ray[2]-ray[0]*z1**2)%prime==0
        line=s.Matrix([[-u,1]]); rows=s.diag(line,line)
        h=s.Matrix([[-z1,1]])*rows
        outer=s.diag(rows,h) if j==1 else s.diag(h,rows)
        W=(outer*J.applyfunc(red)).applyfunc(lambda a:a%prime)
        cert=[]
        for k in (0,1):
            v=s.Matrix([p,q]);T=(W[:,2*k:2*k+2]*v).row_join(W[:,4+2*k:6+2*k]*v)
            minors=[s.Poly(T[list(ix),:].det(),p,q,modulus=prime) for ix in combinations(range(3),2)]
            det=int(s.Matrix([[f.coeff_monomial(m) for m in (p*p,p*q,q*q)] for f in minors]).det())%prime
            assert det;cert.append(det)
        result.append(dict(side=d['isotype'],quartic=str(P.as_expr()),annihilator=[1,z1],graph_quadratic_determinants=cert))
    print(json.dumps(dict(inputs=[ah,bh,ch,rh,gh],prime=prime,i_mod_prime=ii,quartic_root_mod_prime=u,cases=result),indent=2))

if __name__=='__main__': main()
