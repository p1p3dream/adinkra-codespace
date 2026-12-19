"""Signed response gate and generic TN-present reduction for original (2,2)."""
from itertools import combinations, combinations_with_replacement, product
import json

import sympy as s
from sympy.polys.matrices import DomainMatrix

from p05_doublet_carrier_rank4_aligned_outer_one_octic_lift_no import (
    A, B, MB, Bmat, Hn, Dlt, mu, ch, rh, th,
)
from p05_doublet_carrier_rank4_pure_outer_core_generic_no import P, I, mat

x,y,z,w,a,b=s.symbols('x y z w a b')
VAR=(x,y,z,w,a,b)
OUTER=[0,1,2,3,12,13,14,15]


def co(m):
    return s.Matrix(mat(m,I).tolist())


def poly(e):
    return s.Poly(e,*VAR,modulus=P)


def red(m):
    return m.applyfunc(lambda v:poly(v).as_expr())


def mons(n,d):
    if d<0:
        return []
    return [tuple(r.count(i) for i in range(n))
            for r in combinations_with_replacement(range(n),d)]


def main():
    assert s.isprime(P) and I**2%P==P-1
    assert mu==-s.eye(2)
    for j in (0,1):
        assert Hn[0][j]==Hn[1][1-j] and Dlt[0][j]==Dlt[1][1-j]
    amps=s.Matrix([[m[0,0],m[0,2]] for m in Dlt[0]])
    for j in (0,1):
        assert Dlt[0][j]==s.Matrix.hstack(*(amps[j,k]*s.eye(2) for k in (0,1)))
    assert amps.det()

    J=Bmat[0][OUTER,:].row_join(Bmat[1][OUTER,:]).inv()
    h=s.Matrix([[x,y,z,w]])
    e=(a*h).row_join(b*h)*J
    obs=[]
    for side in (0,1):
        pairs=[]
        for j in (0,1):
            off=j*4+2*side
            g=e[:,off:off+2]
            if side:
                g=g*mu.inv()
            pairs.append(g.row_join(e*MB[side][j][OUTER,:]))
        obs.append(pairs)
    # On the two signs the transported-right rows reverse the left rows.
    # Hence every joint 3-minor has the exact factor (a-b)(a+b).
    for sign in (1,-1):
        for j in (0,1):
            assert (obs[1][1-j]-sign*obs[0][j]).subs({a:1,b:sign}).applyfunc(s.expand).is_zero_matrix

    N=s.Matrix.hstack(*A.row_join(B).nullspace())
    assert N.shape==(8,2)
    t=poly(((h*co(N[:4,:])).col_join(h*co(N[4:,:]))).det())
    # Build the residue forms using the same literal matrices and signed rows.
    M=red((a*h).row_join(b*h)*co(J))
    obs=[]
    for side in (0,1):
        for j in (0,1):
            off=j*4+2*side
            g=M[:,off:off+2]
            if side:
                g=g*co(mu.inv())
            obs.append(g.row_join(red(M*co(MB[side][j][OUTER,:]))))
    C=s.Matrix.vstack(*obs)
    triples=list(combinations(range(4),3))
    div=poly(a*a-b*b)
    fs=[t]+[poly(C.extract(i,j).det(method='domain-ge')).exquo(div)
            for i,j in product(triples,repeat=2)]
    basis=[i+j for i,j in product(mons(4,5),mons(2,2))]
    ix={u:i for i,u in enumerate(basis)}
    rows=[]
    for f in fs:
        if f.is_zero:
            continue
        degs={(sum(v[:4]),sum(v[4:])) for v in f.monoms()}
        assert len(degs)==1
        dh,dr=next(iter(degs))
        for uu,vv in product(mons(4,5-dh),mons(2,2-dr)):
            row=[0]*len(basis)
            for powers,k in f.terms():
                row[ix[tuple(i+j for i,j in zip(powers,uu+vv))]]=int(k)%P
            rows.append(row)
    _,selected=DomainMatrix.from_Matrix(s.Matrix(rows).T).convert_to(s.GF(P)).rref()
    assert len(rows)==380 and len(basis)==len(selected)==168
    det=int(DomainMatrix.from_Matrix(s.Matrix([rows[i] for i in selected])).convert_to(s.GF(P)).det())%P
    assert det

    # An actual TN row certifies that the open set (both graph stacks
    # invertible, both allowed slots lines, h not a pair-copy row) is nonempty.
    q=A.T.nullspace()[0].T
    assert (q*A).is_zero_matrix
    ht=co(q*B)
    hdet=int(ht.reshape(2,2).det())%P
    assert hdet
    v=(ht.row_join(2*ht)*co(J))%P
    beta=[];graph_det=[]
    for i in (0,1):
        g=v[:,2*i:2*i+2].col_join(v[:,4+2*i:6+2*i])
        graph_det.append(int(g.det())%P)
        assert graph_det[-1]
        m=(v*co(MB[i][0][OUTER,:])).col_join(v*co(MB[i][1][OUTER,:]))
        beta.append(g.inv_mod(P)*m%P)
    L=s.eye(2).col_join(s.zeros(2));R=s.zeros(2).col_join(s.eye(2))
    slot=[]
    for j in (0,1):
        u0=co(MB[0][j][12*j:12*j+4,:])-L*beta[0]
        u1=co(MB[1][j][12*j:12*j+4,:])-R*beta[1]
        _,ij=DomainMatrix.from_Matrix(u0.row_join(u1)).convert_to(s.GF(P)).rref()
        assert len(ij)==3
        slot.append(len(ij))
    print(json.dumps(dict(inputs=[ch,rh,th],prime=P,i_image=I,
                          coefficient_shape=[len(rows),len(basis)],minor_rows=selected,minor_det=det,
                          open_set_witness=dict(tn_row_mod_p=[int(v) for v in co(q)],
                                                h_mod_p=[int(v) for v in ht],h_pair_det=hdet,
                                                response_ratio=[1,2],graph_dets=graph_det,slot_profile_ranks=slot)),
                     indent=2))


if __name__=='__main__':
    main()
