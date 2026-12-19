"""Necessary covariant physical commutant on the signed old wave space."""
from hashlib import sha256
from itertools import combinations
import json
from sympy import QQ_I
from sympy.polys.matrices import DomainMatrix

from p05_doublet_gauge_spin32 import Data, Fiber, Lift, ROOT, MTR, EXT, I, eye, Z, join, point, rank, s, zero
from p05_doublet_pair_transport import back_rotated_charges


def graded(a,b):
    return Z(a.rows,b.cols).row_join(a).col_join(b.row_join(Z(b.rows,a.cols)))


def charge_model():
    D=Data(); gb,gf,g2=D.gauge_coefficients()
    F=Fiber(D,point(1,1,0),gb,gf,g2)
    # Use the whole literal Euler kernel in temporal section. Do not
    # reconstruct the two transported orbits or their form projections.
    def physics(K,U,section,rr):
        B=join(K.col_join(U[rr,:]).nullspace())
        assert B.cols==32 and zero(section*B-B)
        return B
    B=physics(F.kb,D.B,F.redB,D.b0)
    W=physics(F.kf,D.F,F.redF,D.f0)
    BL,WL=Lift(B),Lift(W)
    bf,fb,g=back_rotated_charges(D,F)
    assert g==8*eye(8)
    Q=[graded(BL.coordinates(a*W),WL.coordinates(b*B))
          for a,b in zip(F.bf[:4]+bf[4:],F.fb[:4]+fb[4:])]
    for i in range(8):
        for j in range(i,8):
            assert zero(Q[i]*Q[j]+Q[j]*Q[i]-16*int(i==j)*eye(64))
    assert all(zero(a*W) for a in F.bf[4:]+bf[:4])
    assert all(zero(a*B) for a in F.fb[4:]+fb[:4])
    return D,F,B,W,Q


def clifford_commutant(Q):
    u=[(Q[2*i]+I*Q[2*i+1])/2 for i in range(4)]
    d=[(Q[2*i]-I*Q[2*i+1])/16 for i in range(4)]
    X=s.SparseMatrix.vstack(*d)
    z=[X[:,32*p:32*p+32].nullspace() for p in range(2)]
    raw=[join(a) if a else Z(32,0) for a in z]
    dims=[a.cols for a in raw]
    vac=Z(64,0)
    for j,x in enumerate(raw):
        vac=vac.row_join(x.col_join(Z(32,x.cols)) if j==0 else Z(32,x.cols).col_join(x))
    assert vac.cols==4
    y=[]
    for j in range(5):
        for w in combinations(range(4),j):
            m=vac
            for a in w:
                m=u[a]*m
            y.append(m)
    U=join(y)
    assert U.shape==(64,64) and rank(U)==64
    V=U.inv()
    end=[]
    for j in range(4):
        for k in range(4):
            if (j<dims[0])!=(k<dims[0]):continue
            e=s.SparseMatrix(64,64,{(j+4*i,k+4*i):1 for i in range(16)})
            a=U*e*V
            assert zero(a[:32,32:]) and zero(a[32:,:32])
            assert all(zero(a*q-q*a) for q in Q)
            end.append(a)
    return dims,end,U,V


def old_projections(D,F,B):
    # At q=0 these are the scalar and one-form isotypic summands
    # of the timelike Spin(4) gauge quotient. No tensor rank is measured.
    b_in=D.B*B; L=Lift(B)
    maps=[]
    k=EXT[3]
    idx=MTR+k
    for degree in (0,1):
        raw=s.SparseMatrix.from_dok(b_in.rows,b_in.cols,
            {(i,j):x for (i,j),x in b_in.todok().items() if sum(a<5 for a in idx[i])==degree})
        m=L.coordinates(F.redB*D.basisB.coordinates(raw))
        assert m*m==m
        maps.append(m)
    assert zero(maps[0]*maps[1]) and zero(maps[1]*maps[0])
    return maps


def constraints(end, *k):
    cols=[]
    for x in end:
        cols.append(s.SparseMatrix.vstack(*[(x[:32,:32]*a-a*x[:32,:32]).reshape(1024,1) for a in k]))
    return join(cols)


def basis_cols(X):
    return list(DomainMatrix.from_Matrix(s.SparseMatrix(X)).convert_to(QQ_I).rref()[1])


def multiplicity_algebra(U,Ui,v):
    """The algebra of all Fock coefficients of the bosonic vector projection."""
    C=Ui*s.SparseMatrix.diag(v,Z(32,32))*U
    blocks=[C[4*i:4*i+4,4*j:4*j+4] for i in range(16) for j in range(16)]
    G=eye(4).reshape(16,1).row_join(join([a.reshape(16,1) for a in blocks]))
    piv=basis_cols(G)
    seed=[G[:,i].reshape(4,4) for i in piv]
    basis=seed
    hist=[len(basis)]
    while len(basis)<16:
        add=basis+[a*b for a in seed for b in basis]
        R=join([a.reshape(16,1) for a in add])
        basis=[add[i] for i in basis_cols(R)]
        hist.append(len(basis))
        if hist[-1]==hist[-2]:break
    assert len(basis)==16
    det=join([a.reshape(16,1) for a in basis]).det()
    assert det
    return dict(initial_span_columns=[[-1,-1] if i==0 else [(i-1)//16,(i-1)%16] for i in piv],
                dimensions=hist,final_basis_determinant=str(s.expand(det)))


def ld_minor(C):
    cs=basis_cols(C)
    rs=basis_cols(C[:,cs].T)
    assert len(rs)==len(cs)==15
    d=s.expand(C[rs,cs].det())
    assert d
    return dict(rows=rs,columns=cs,determinant=str(d))


def main():
    D,F,B,W,Q=charge_model()
    vac,end,U,Ui=clifford_commutant(Q)
    S,V=old_projections(D,F,B)
    Cv=constraints(end,V)
    Cs=constraints(end,S)
    assert vac==[0,4] and len(end)==16 and rank(Cv)==15 and rank(Cs)==12
    assert zero(Cv*join([s.SparseMatrix(16,1,{(5*j,0):1 for j in range(4)})]))
    alg=multiplicity_algebra(U,Ui,V)
    # Positive control: ordinary metric vs form is a genuine gauge/Euler
    # splitting, but taking its metric summand with zero odd image is not
    # supersymmetric. The old even K has no metric/form cross coefficient.
    # Raw columns of D.B follow the metric / three-form order.
    assert all(zero(k[:66,14:]) and zero(k[66:,:14]) for k in D.kb.values())
    pb=Lift(B).coordinates(F.redB*B[:14,:].col_join(Z(44,32)))
    assert pb*pb==pb
    metric=s.SparseMatrix.diag(pb,Z(32,32))
    bad=[rank(metric*q-q*metric) for q in Q]
    assert all(bad)
    root=ROOT/'docs/11d-offshell-work/P05'
    pins={
        'p05_doublet_pair_transport-20261202.json':'bad45f427836c78c03e0cff984cff6558d2f78bf751e943344064607cd481792',
    }
    assert all(sha256((root/k).read_bytes()).hexdigest()==v for k,v in pins.items())
    print(json.dumps(dict(schema='p05-full-signed-covariant-wave-commutant-v1',transport_reference=pins,
        literal_wave_dims=[32,32],vacuum_parities=vac,graded_charge_commutant=len(end),
        scalar_projection_constraint_rank=rank(Cs),one_form_projection_constraint_rank=rank(Cv),
        surviving_covariant_wave_commutant_dimension=1,
        one_form_commutator_minor=ld_minor(Cv),multiplicity_algebra_of_one_form_projection=alg,
        metric_only_gauge_Euler_projector_charge_defect_ranks=bad,
        scope='necessary zero-tilt limit of regular 5D covariant charge-compatible old gauge/Euler splitting, no tensor projection census'),
        indent=2))


if __name__=='__main__':main()
