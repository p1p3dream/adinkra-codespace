"""The partner response in both mixed rank-four branches must have rank two."""
from itertools import combinations, product
import json

import sympy as s
from sympy.polys.matrices import DomainMatrix

from p05_doublet_carrier_rank4_aligned_outer_one_octic_lift_no import MB, Bmat, ch, rh
from p05_doublet_carrier_rank4_pure_outer_core_generic_no import P, I, mat, scalar
from p05_doublet_carrier_spin4_returns import read

x,y,a,b,c,d=s.symbols('x y a b c d')
variables=(x,y,a,b,c,d)


def red(m):
    return m.applyfunc(lambda v:s.Poly(v,*variables,modulus=P).as_expr())


def reduce_coeff(v):
    return sum(scalar(k,I)*s.prod(var**e for var,e in zip(variables,powers))
               for powers,k in s.Poly(v,*variables,domain=s.QQ_I).terms())


def mons(i,j,k):
    return [(i-l,l,j-v,v,k-w,w)
            for l,v,w in product(range(i+1),range(j+1),range(k+1))]


def main():
    _, prev=read('six-rank-four-mixed-outer-three-no-20261202.json',
                 'a4507f6107ed4f12f687e5529a76d3458a3f5e393044d66d269ffa62e5e566c7')
    _, caps=read('p05_doublet_carrier_rank4_mixed_two_aug_caps-20261202.json',
                 '1dd38fc137f681c625ea93a6387f04df43d821a5ace4dceac4c07c1da3769204')
    assert s.isprime(P) and I**2%P==P-1
    graph=s.diag(s.Matrix([[x,y]]),s.Matrix([[x,y]]))
    outer=[0,1,2,3,12,13,14,15]
    assert Bmat[0][outer,:].row_join(Bmat[1][outer,:]).det()
    data=[]
    for side in (0,1):
        partner=1-side
        own=[2*side,2*side+1,12+2*side,13+2*side]
        other=[2*partner,2*partner+1,12+2*partner,13+2*partner]
        def ker(m):
            free=m[own,:]
            assert scalar(free.det(),I)
            u=-graph*m[other,:]*free.inv()
            e=s.zeros(2,16)
            for k in range(4):
                e[:,own[k]]=u[:,k]
                e[:,other[k]]=graph[:,k]
            assert (e*m).applyfunc(s.expand).is_zero_matrix
            return e
        kf,kg=map(ker,(Bmat[side],Bmat[partner]))
        e=red(((s.Matrix([[a,b]])*kf).col_join(s.Matrix([[c,d]])*kg)).applyfunc(reduce_coeff))
        m=red(e[:,own[:2]].row_join(e*s.Matrix(mat(MB[side][0],I).tolist()))
              .col_join(e[:,own[2:]].row_join(e*s.Matrix(mat(MB[side][1],I).tolist()))))
        triples=list(combinations(range(4),3))
        fs=[s.Poly(m.extract(i,j).det(method='domain-ge'),*variables,modulus=P)
            for i in triples for j in triples]
        target=(3,3,3)
        basis=mons(*target)
        ix={v:i for i,v in enumerate(basis)}
        rows=[]
        for f in fs:
            assert not f.is_zero
            ds={tuple(sum(u[2*k:2*k+2]) for k in range(3)) for u in f.monoms()}
            assert len(ds)==1
            deg=next(iter(ds))
            assert deg in ((3,2,1),(3,1,2))
            for mult in mons(*(n-k for n,k in zip(target,deg))):
                row=[0]*len(basis)
                for u,k in f.terms():
                    row[ix[tuple(v+w for v,w in zip(u,mult))]]=int(k)%P
                rows.append(row)
        _,selected=DomainMatrix.from_Matrix(s.Matrix(rows).T).convert_to(s.GF(P)).rref()
        assert len(rows)==96 and len(basis)==len(selected)==64
        det=int(DomainMatrix.from_Matrix(s.Matrix([rows[i] for i in selected])).convert_to(s.GF(P)).det())%P
        assert det!=0
        data.append(dict(rank_two_side=side,target_multidegree=target,shape=[96,64],
                         minor_rows=selected,determinant=det))
    print(json.dumps(dict(inputs=[ch,rh,prev,caps],prime=P,i_image=I,cases=data),indent=2))


if __name__=='__main__':
    main()
