"""Compare the two forced raw probe lines on the zero-middle finite atlas."""
from itertools import combinations, permutations
import json
import sympy as s
from p05_doublet_carrier_spin4_complement_extended16 import mf
from p05_doublet_carrier_spin4_returns import read

def main():
    rec,rh=read('p05_doublet_carrier_rank3_middle_zero_line_atlas-20261202.json',
                'e7238232554ac4ddacffda21127a6e83bdf8ef973ebfddafafc419ef883ee9ab')
    atlas,_=read('p05_doublet_carrier_rank3_low_mismatch_atlas-20261202.json',rec['graph_atlas_sha256'])
    G=mf(16,16,atlas['coframe_inverse'])
    maps=[(G*mf(16,4,d['middle_to_outer_probe_map'])).to_Matrix() for d in rec['mixed_mismatch_cases']]
    u=s.Symbol('u')
    def poly(x): return s.Poly(x,u,domain=s.QQ_I)
    def decode(a): return s.Poly.from_list([s.sympify(v) for v in a],u,domain=s.QQ_I)
    tn,th=read('p05_doublet_carrier_rank3_tn_no_zero_escape-20261202.json',
               '944da58d4f8b5afccd6321b796ba673a223e4b7d1aecd9769c40104e5d1a656f')
    (A,B),(C,D)=[[mf(6,4,x) for x in case['outer_maps']] for case in tn['cases']]
    assert A==D and B==C and A.hstack(B).rank()==6
    K=A.hstack(B).nullspace(divide_last=True).transpose().to_Matrix()
    assert K.shape==(8,2)
    report=[]
    for branch in ['aligned_factor','independent_factor']:
        P=decode(rec[branch]); assert P.is_irreducible
        v=decode(rec['right_parameter']).rem(P)
        def det(M):
            total=poly(0)
            for perm in permutations(range(3)):
                term=poly((-1)**sum(perm[i]>perm[j] for i,j in combinations(range(3),2)))
                for i,j in enumerate(perm): term=(term*M[i][j]).rem(P)
                total+=term
            return total.rem(P)
        E=[[[poly(M[base,k])+t*poly(M[base+1,k]) for k in range(4)]
             for base,t in [(0,poly(u)),(2,v),(12,poly(u)),(14,v)]] for M in maps]
        def dot(x,y): return sum((a*b for a,b in zip(x,y)),poly(0)).rem(P)
        def apply(x,M): return [dot(x,c) for c in zip(*M)]
        def ker(M):
            for cols in combinations(range(4),3):
                line=[(-1)**i*det([[M[r][c] for c in cols] for r in range(4) if r!=i])
                      for i in range(4)]
                if any(line):
                    assert not any(apply(line,M))
                    return line
            raise AssertionError('rank below three')
        L=apply(ker(E[1]),E[0]); R=apply(ker(E[0]),E[1])
        assert any(L) and any(R)
        minors=[(L[a]*R[b]-L[b]*R[a]).rem(P) for a,b in combinations(range(4),2)]
        witness=next(((j,m) for j,m in enumerate(minors) if m),None)
        report.append(dict(branch=branch,degree=P.degree(),probe_lines_equal=witness is None,
                           separating_minor=None if witness is None else dict(index=witness[0],
                           coefficients=[str(z) for z in witness[1].all_coeffs()])))
        j=next(k for k in range(4) if L[k])
        line=[(z*L[j].invert(P)).rem(P) for z in L]
        # The two rows qA, qB must each be proportional to this line.
        constraints=[[poly(M[i,k])-line[k]*poly(M[i,j]) for i in range(6)]
                     for M in (A.to_Matrix(),B.to_Matrix()) for k in range(4) if k!=j]
        piv=[]; detprod=poly(1)
        for col in range(6):
            i=len(piv); nz=next((r for r in range(i,6) if constraints[r][col]),None)
            if nz is None: continue
            if nz!=i:
                constraints[i],constraints[nz]=constraints[nz],constraints[i]
                detprod=-detprod
            c=constraints[i][col]
            detprod=(detprod*c).rem(P)
            inv=c.invert(P)
            row=[(inv*z).rem(P) for z in constraints[i]]
            for r in range(i+1,6):
                k=constraints[r][col]
                constraints[r]=[(a-k*b).rem(P) for a,b in zip(constraints[r],row)]
            piv.append(col)
        report[-1].update(line_pivot=j,required_tn_system_rank=len(piv),
                          determinant=[str(z) for z in detprod.all_coeffs()] if len(piv)==6 else None)
        dual=[[dot(line,[poly(K[4*half+i,k]) for i in range(4)]) for k in range(2)] for half in range(2)]
        cert=(dual[0][0]*dual[1][1]-dual[0][1]*dual[1][0]).rem(P)
        assert cert and cert.gcd(P).is_one and len(piv)==6
        report[-1]['dual_determinant']=[str(z) for z in cert.all_coeffs()]
    print(json.dumps(dict(source_sha256=rh,tn_sha256=th,cases=report),indent=2))

if __name__=='__main__': main()
