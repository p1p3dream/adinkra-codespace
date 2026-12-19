"""Independent rank-four/visible-two no-go via projected probes and polynomial cores."""
import argparse
from functools import reduce
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

from p05_doublet_carrier_spin4_complement_extended16 import bind, entries, mf
from p05_doublet_carrier_spin4_returns import da, read
from p05_doublet_gauge_spin32 import s
from p05_six_silent_one_form_exact import dm


def modular_full_rank(forms,n,t,u):
    """A nonzero minor over the split prime proves the exact coefficient rank."""
    p=1009
    I=next(x for x in range(p) if x*x%p==p-1)
    k=(n+1)**2
    def red(v):
        return int(v.numerator)*pow(int(v.denominator),-1,p)%p
    mat=[]
    for f in forms:
        v=s.Poly(f,t,u,domain=s.QQ_I)
        row=[0]*k
        for (i,j),c in v.rep.to_dict().items():
            assert i<=n and j<=n
            row[(n+1)*i+j]=(red(c.x)+I*red(c.y))%p
        mat.append(row)
    order=list(range(len(mat)))
    det=1
    for j in range(k):
        pivot=next(i for i in range(j,len(mat)) if mat[i][j])
        if pivot!=j:
            mat[pivot],mat[j]=mat[j],mat[pivot];order[pivot],order[j]=order[j],order[pivot]
        a=mat[j][j]
        det=(det*a)%p
        mat[j]=[x*pow(a,-1,p)%p for x in mat[j]]
        for i in range(j+1,len(mat)):
            z=mat[i][j]
            if z:
                mat[i]=[(a-z*b)%p for a,b in zip(mat[i],mat[j])]
    assert det
    return dict(prime=p,image_of_i=I,monomial_degree_per_factor=n,rank=k,
                rows_for_exact_nonzero_minor=order[:k],reduced_minor_determinant=det)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    _,h=read('p05_doublet_carrier_rank4_visible_two_both_active-20261202.json',
              '6adb2b302464efd27ec21232b462ae1b8033559b50a728a1a08a4cfc914b6a71')
    r,rh=read('p05_doublet_carrier_rank3_tn_no_zero_escape-20261202.json',
              '944da58d4f8b5afccd6321b796ba673a223e4b7d1aecd9769c40104e5d1a656f')
    swaps=[[mf(6,4,z) for z in d['outer_maps']] for d in r['cases']]
    assert swaps[0]==swaps[1][::-1]
    A,B=[m.to_Matrix() for m in swaps[0]]
    t,u=s.symbols('t u')
    E=s.diag(s.Matrix([1,t]),s.Matrix([1,t]))
    D=(A*E).row_join(B*E)
    coeff={}
    for i in range(6):
        for j in range(4):
            for k in range(2):
                v=s.expand(D[i,j]).coeff(t,k)
                for l in range(3):
                    coeff[4*(k+l)+j,6*l+i]=v
    N=dm(s.SparseMatrix(16,18,coeff)).nullspace(divide_last=True)
    assert N.shape==(2,18)
    N0=N.to_Matrix()
    Q=s.Matrix(2,6,lambda i,j:sum(N0[i,6*k+j]*t**k for k in range(3)))
    P=s.Matrix(6,2,lambda i,j:sum(s.conjugate(N0[j,6*k+i])*u**k for k in range(3)))
    assert (Q*D).applyfunc(s.expand).is_zero_matrix
    ds=[s.Poly(Q.extract([0,1],x).det(),t,domain=s.QQ_I) for x in combinations(range(6),2)]
    assert reduce(lambda a,b:a.gcd(b),ds).is_one and Q.applyfunc(lambda x:x.coeff(t,2)).rank()==2

    sf,T,N,_=bind();F=T*N
    d=sf[0];V=[q*F for q in d['K']]
    G=[[(da(a)*d['Si']*b).to_Matrix() for b in V] for a in V]
    blocks=[Q*B*P for B in (G[0][2],G[2][0],G[0][0]-G[2][2])]
    z0=modular_full_rank([x for B in blocks for x in B],2,t,u)
    Z=(Q*(G[1][1]/2-G[0][0])*P).row_join(-Q*G[0][2]*P)
    Z=Z.col_join((-Q*G[2][0]*P).row_join(Q*(G[1][1]/2-G[2][2])*P)).applyfunc(s.expand)
    z1=modular_full_rank([Z.extract(a,b).det() for a in combinations(range(4),2)
                         for b in combinations(range(4),2)],4,t,u)
    out=dict(schema='p05-rank-four-visible-two-projected-no-v1',
             source_both_active_sha256=h,source_tn_outer_probe_maps_sha256=rh,
             shared_parity_kernel_basis_quadratic_coefficients=entries(dm(N0)),
             basis_finite_maximal_minors_gcd='1',basis_infinity_rank=2,
             outer_zero=z0,outer_rank_one=z1,
             conclusion='Total rank four and visible rank two excluded by the projected chiral-free probes and exact coefficient ranks.')
    b=(json.dumps(out,indent=2)+'\n').encode();a.out.write_bytes(b)
    print(sha256(b).hexdigest())


if __name__=='__main__':
    main()
