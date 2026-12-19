"""Outer rank one on ker(m): exact signed probe response on the aligned chart."""
import json
from itertools import combinations
import sympy as s
from p05_doublet_carrier_spin4_complement_extended16 import mf
from p05_doublet_carrier_spin4_returns import read

def main():
    r,rh=read('p05_doublet_carrier_rank3_low_mismatch_atlas-20261202.json',
              '5fc1aac3b3b4955a564d1d19f5376d439b73bed8ab7281f04026440a8c8ac59e')
    w,wh=read('p05_doublet_carrier_rank3_middle_zero_line_atlas-20261202.json',
              'e7238232554ac4ddacffda21127a6e83bdf8ef973ebfddafafc419ef883ee9ab')
    z,zh=read('p05_doublet_carrier_rank3_tn_no_zero_escape-20261202.json',
              '944da58d4f8b5afccd6321b796ba673a223e4b7d1aecd9769c40104e5d1a656f')
    Gi=mf(16,16,r['coframe_inverse']); mu=mf(2,2,r['right_middle_change']).to_Matrix()
    H=[(Gi*mf(16,4,d['middle_to_outer_probe_map'])).extract([0,1,2,3,12,13,14,15],range(4))
       for d in w['mixed_mismatch_cases']]
    J=H[0].hstack(H[1]).inv().to_Matrix()
    (A,B),(C,D)=[[mf(6,4,x) for x in d['outer_maps']] for d in z['cases']]
    assert A==D and B==C and A.hstack(B).rank()==6
    N=A.hstack(B).nullspace(divide_last=True).transpose().to_Matrix()
    x,y,a,b=s.symbols('x y a b')
    def mat(x,y,a,b):
        L=s.Matrix([[x,y]]); R=L*mu
        F=a*J[:4,:]+b*J[4:,:]
        return s.Matrix.hstack(*[F[:,2*j]*g[1]-F[:,2*j+1]*g[0] for j,g in enumerate([L,R,L,R])]).applyfunc(s.expand)
    def poly(f): return s.Poly(f,y,domain=s.QQ_I)
    P=s.Poly.from_list([s.sympify(v) for v in w['aligned_factor']],y,domain=s.QQ_I)
    assert P.degree()==4 and P.is_irreducible and P.gcd(P.diff()).is_one
    det=mat(1,y,1,b).det(method='domain-ge')
    const=s.cancel(det/((1-b*b)**2*P.as_expr()))
    assert const and not const.free_symbols
    # The determinant has bidegree (4,4) before dehomogenization, so
    # the identity homogenizes and includes both infinity divisors.
    def red(f): return poly(f).rem(P).as_expr()
    M0=mat(1,y,1,0); M1=mat(1,y,0,1)
    adj=M0.adjugate().applyfunc(red)
    h=next(adj[j,:] for j in range(4) if any(adj[j,:]))
    assert not any((h*M0).applyfunc(red)) and not any((h*M1).applyfunc(red))
    n=next(e for e in h if e); h=(h*poly(n).invert(P).as_expr()).applyfunc(red)
    dual=(h*N[:4,:]).col_join(h*N[4:,:]).applyfunc(red)
    t=poly(dual.det()).rem(P)
    inv=t.invert(P); assert (t*inv).rem(P).is_one
    signs=[]
    for k in (1,-1):
        M=mat(1,y,1,k)
        def minors(d):
            return [poly(M.extract(i,j).det()) for i in combinations(range(4),d) for j in combinations(range(4),d)]
        assert all(p.is_zero for p in minors(3))
        g=poly(0)
        for p in minors(2): g=g.gcd(p)
        assert g.is_one and mat(0,1,1,k).rank()==2
        def tnquad(h):
            return (h*N[:4,:]).col_join(h*N[4:,:]).det()
        # Polynomial cofactor rows, each annihilating all columns since rank <=2.
        divisor=poly(0)
        for cols in combinations(range(4),2):
            for rows in combinations(range(4),3):
                h=s.zeros(1,4)
                for j,i in enumerate(rows):
                    h[i]=(-1)**j*M.extract([r for r in rows if r!=i],cols).det()
                divisor=divisor.gcd(poly(tnquad(h)))
                if divisor.is_one: break
            if divisor.is_one: break
        inf=mat(0,1,1,k).T.nullspace()
        assert divisor.is_one and any(tnquad(h.T)!=0 for h in inf+[inf[0]+inf[1]])
        signs.append(dict(right_over_left=k,rank_all_graph_points=2,
                          tn_quadric_never_identically_zero=True,max_probe_lines_per_graph=2))
    print(json.dumps(dict(source_hashes=[rh,wh,zh],det_constant=str(const),
                          aligned_quartic=w['aligned_factor'],exceptional_tn_determinant=str(t.as_expr()),
                          exceptional_tn_inverse=str(inv.as_expr()),signed_pencils=signs),indent=2))

if __name__=='__main__': main()
