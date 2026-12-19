"""Zero-middle (1,1): rule out a 3D outer projection at every root of the finite atlas."""
from itertools import combinations
import json
import sympy as s
from p05_doublet_carrier_spin4_complement_extended16 import bind,mf
from p05_doublet_carrier_spin4_returns import da,read

def main():
    r,rh=read('p05_doublet_carrier_rank3_middle_zero_line_atlas-20261202.json',
              'e7238232554ac4ddacffda21127a6e83bdf8ef973ebfddafafc419ef883ee9ab')
    at,ah=read('p05_doublet_carrier_rank3_low_mismatch_atlas-20261202.json',r['graph_atlas_sha256'])
    mat,mh=read('p05_doublet_carrier_rank3_cross_pencil_matrix-20261202.json',r['cross_pencil_matrix_sha256'])
    tn,th=read('p05_doublet_carrier_rank3_tn_no_zero_escape-20261202.json',
               '944da58d4f8b5afccd6321b796ba673a223e4b7d1aecd9769c40104e5d1a656f')
    _,kh=read('six-rank-three-eight-probe-lines-20261202.json')
    G=mf(16,16,at['coframe_inverse']); sf,_,_,_=bind()
    F=[(G*mf(16,4,m['middle_to_outer_probe_map'])).to_Matrix() for m in r['mixed_mismatch_cases']]
    A,B=[mf(6,4,x).to_Matrix() for x in tn['cases'][0]['outer_maps']]
    C,D=[mf(6,4,x).to_Matrix() for x in tn['cases'][1]['outer_maps']]
    assert (A,B)==(D,C)
    x=s.Symbol('x')
    def decode(v): return s.Poly.from_list([s.sympify(a) for a in v],x,domain=s.QQ_I)
    def line(M,u,v):
        return s.Matrix.vstack(*(M[i,:]+t*M[i+1,:] for i,t in [(0,u),(2,v),(12,u),(14,v)]))
    V=decode(r['right_parameter']); cases=[]
    for branch,p,ii,u in [('independent_factor',1021,374,195),('aligned_factor',1013,45,627)]:
        P=decode(r[branch])
        assert P.degree()==4 and P.is_irreducible and s.isprime(p) and ii**2%p==p-1
        def red(z):
            a,b=s.sympify(z).as_real_imag()
            def rat(v):
                n,d=map(int,v.as_numer_denom()); return n*pow(d,-1,p)%p
            return (rat(a)+ii*rat(b))%p
        def ev(poly):
            k=0
            for a in poly.all_coeffs(): k=(k*u+red(a))%p
            return k
        assert ev(P)==0
        v=ev(V); E=[line(m.applyfunc(red),u,v).applyfunc(lambda a:a%p) for m in F]
        def lc(M):
            for jj in combinations(range(4),3):
                h=s.Matrix([[(-1)**j*M.extract([i for i in range(4) if i!=j],jj).det()%p for j in range(4)]])
                if any(h):
                    assert not any((h*M).applyfunc(lambda a:a%p))
                    return h,jj
            raise AssertionError('rank-three chart lost in specialization')
        K=[lc(e) for e in E]; kl,kr=[t[0] for t in K]
        result=dict(branch=branch,prime=p,i_mod_prime=ii,root=u,cofactor_columns=[k[1] for k in K])
        if branch=='independent_factor':
            h=[kr*E[0],kl*E[1]]
            complement=next(j for j in combinations(range(4),2) if kl.col_join(kr).col_join(s.eye(4)[list(j),:]).det()%p)
            pencils=[]
            for j in complement:
                rows=[]
                for i in (0,1):
                    a=h[i].col_join(E[i][j,:])
                    for T in (A,B):
                        Z=T.applyfunc(red)
                        for tri in combinations(range(4),3):
                            rows.append([a.col_join(Z[k,:])[:,tri].det()%p for k in range(6)])
                pencils.append(s.Matrix(rows))
            L,R=pencils
            M=L.row_join(R).row_join(s.zeros(16,6)).col_join(s.zeros(16,6).row_join(L).row_join(R))
            from sympy.polys.matrices import DomainMatrix
            ids=list(DomainMatrix.from_Matrix(M.T).convert_to(s.GF(p)).rref()[1])
            assert len(ids)==18
            det=int(M[ids,:].det(method='domain-ge')%p); assert det
            result.update(complement=complement,pivot_rows=ids,lifted_det=det)
        else:
            assert (V-s.Poly(x,x,domain=s.QQ_I)).rem(P).is_zero
            assert (line(F[0],x,x)[[3,2,1,0],:]+line(F[1],x,x)).applyfunc(s.expand)==s.zeros(4,4)
            tests=[]
            for sign in (1,-1):
                choices=[s.Matrix([[1,0,0,sign]]),s.Matrix([[0,1,sign,0]])]
                for num,w in enumerate(choices):
                    W=kl.col_join(kr).col_join(w)
                    ix=next((j for j in combinations(range(4),3) if W[:,j].det()%p),None)
                    if ix is not None: break
                assert ix is not None
                base=mf(16,6,mat['individual'][0]['base_cross_probes']).extract(range(14),[0,1])
                C=[]
                for j in (0,2):
                    M=(G*da(sf[0]['K'][j].extract(range(14),range(2,18)))*sf[0]['Si']*base).to_Matrix()
                    C.append(W[:,j].row_join(W*line(M.applyfunc(red),u,v)))
                T=C[0].col_join(C[1]); rows=next(j for j in combinations(range(6),3) if T[j,:].det()%p)
                tests.append(dict(sign=sign,eigenvector_index=num,basis_minor_columns=ix,rows=rows,det=int(T[rows,:].det()%p)))
            result['invariant_plane_tests']=tests
        cases.append(result)
    print(json.dumps(dict(inputs=[rh,ah,mh,th,kh],cases=cases),indent=2))

if __name__=='__main__': main()
