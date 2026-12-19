"""Pin equal nonzero deviations to one octic graph orbit per signed outer line."""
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
    dev,dh=read('p05_doublet_carrier_rank3_tn_cross_split-20261202.json')
    c0=[mf(3,6,m).to_Matrix() for m in dev['sides'][0]['invisible_coefficients_before_metric_weights']]
    middle=s.Matrix.vstack(c0[0][1,:2],c0[1][1,:2])/2
    cor=[s.Matrix.vstack(c0[0][j,2:],c0[1][j,2:])/4 for j in (0,2)]
    TT=A.hstack(B).to_Matrix().col_join(cor[0].row_join(cor[1]))
    inv=TT.inv()[:,6:]*middle
    records=[]
    _,ph=read("p05_doublet_carrier_rank4_aligned_outer_one_probes-20261202.json","a5633957e89e96495529bb8999d5d4b03fff7c66ad46cc37ec891245fec1fd35")
    assert middle==s.I*s.eye(2)/2
    for eps in (1,-1):
        w=s.Matrix([[p,q,eps*q,eps*p]])
        h=w*raw[0]
        Z=s.diag(h,h)*inv
        ds=[w[2+i]*(w*mid[i][0])-w[i]*(w*mid[i][1]) for i in range(2)]
        fs=[Z.det()]+[Z[j,:].col_join(d).det() for j in range(2) for d in ds]
        fs=[s.Poly(f.subs({x:1,p:1}),q,domain=s.QQ_I.poly_ring(y)) for f in fs]
        rr=[s.Poly(s.resultant(fs[0].as_expr(),b.as_expr(),q),y,domain=s.QQ_I) for b in fs[1:]]
        g=rr[0]
        for z in rr[1:]:g=g.gcd(z)
        g=g.monic()
        assert all(f.degree()==10 for f in rr)
        assert g.degree()==8 and g.is_irreducible
        P=lambda z:s.Poly(z,y,domain=s.QQ_I)
        assert g.gcd(P(fs[0].LC())).is_one
        sub=s.Poly(s.subresultants(fs[0].as_expr(),fs[1].as_expr(),q)[-2],q)
        assert sub.degree()==1
        a0,a1=map(P,(sub.nth(0),sub.nth(1)))
        root=(-a0*a1.invert(g)).rem(g)
        for F in fs:
            out=P(0)
            for coef in F.all_coeffs():
                out=(out*root+P(coef)).rem(g)
            assert out.is_zero
        records.append(dict(sign=eps, homogeneous_resultant_degrees=[f.degree() for f in rr],
                            graph_polynomial=list(map(str,g.all_coeffs())),slot_ratio_polynomial=list(map(str,root.all_coeffs())),
                            graph_degree=8,irreducible_over_gaussian_rationals=True))
    print(json.dumps(dict(input_hashes=[ph,sh,ch,rh,zh,dh],cases=records,
                         scope="equal nonzero TN middle deviations on outer rank one, projected TN and middle-profile conditions only"),indent=2))
if __name__=='__main__':main()
