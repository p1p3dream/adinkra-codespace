"""Extract both gravitino vector pairs and test local potential readout ranks."""
from hashlib import sha256
from itertools import combinations
import json

from p05_doublet_gauge_spin32 import (
    Data, Fiber, Lift, ROOT, UNIT, MTR, EXT, I, eye, Z, gauge, join, met, rank, s, tens, zero,
)
from p05_doublet_untilted_gravitino import independent

EX5={r:tuple(combinations(range(5),r)) for r in range(1,4)}
ETA=(-1,1,1,1,1)


def wedge5(p,r):
    a={x:i for i,x in enumerate(EX5[r])}
    return s.SparseMatrix(len(EX5[r+1]),len(EX5[r]),{
        (i,a[v[:j]+v[j+1:]]):(-1)**j*p[k]
        for i,v in enumerate(EX5[r+1]) for j,k in enumerate(v) if p[k]})


def interior5(p,r):
    a={x:i for i,x in enumerate(EX5[r-1])}
    return s.SparseMatrix(len(EX5[r-1]),len(EX5[r]),{
        (a[v[:j]+v[j+1:]],i):(-1)**j*ETA[k]*p[k]
        for i,v in enumerate(EX5[r]) for j,k in enumerate(v) if p[k]})


def star5(r):
    return s.SparseMatrix(len(EX5[5-r]),len(EX5[r]),{
        (i,EX5[r].index(tuple(j for j in range(5) if j not in u))):
        (-1)**sum(k>j for k in u for j in range(5) if j not in u)
        *s.prod(ETA[j] for j in range(5) if j not in u)
        for i,u in enumerate(EX5[5-r])})


def general_symbols():
    p=s.symbols('p0:5')
    d1,d2=wedge5(p,1),wedge5(p,2)
    i2,i3=interior5(p,2),interior5(p,3)
    assert zero(d2*d1)
    assert zero(d1*i2+i3*d2-sum(eta*x*x for eta,x in zip(ETA,p))*eye(10))


def select(u):
    return s.SparseMatrix(len(u),231,{(i,j):1 for i,j in enumerate(u)})


def curl_readout(P):
    u=s.Matrix(P[:5])
    h=[select([MTR.index((i,j)) for i in range(5)]) for j in (5,9)]
    a=[select([66+EXT[3].index((i,*t)) for i in range(5)]) for t in ((7,9),(5,7))]
    b=[select([66+EXT[3].index((*v,j)) for v in EX5[2]]) for j in (5,9)]
    H=[wedge5(u,1)*x for x in h]
    A=[wedge5(u,1)*x for x in a]
    B=[wedge5(u,2)*x for x in b]
    R=s.SparseMatrix.vstack(*H,*A,*B)
    K0,K1,_,_=gauge(s.Matrix(P))
    assert zero(R*s.SparseMatrix.diag(K0,K1))
    return H,A,B


def partner(D,F,signs,screen,u,internal_pair,gamma):
    J=[D.g[a]*D.g[a+1] for a in (5,7,9)]
    X=join(s.SparseMatrix.vstack(*(g-sign*I*eye(32) for sign,g in zip(signs,J)),
                                  F.slash).nullspace())
    assert X.cols==2
    C=join([g*X for g in gamma])
    seed=D.basisF.coordinates(s.kronecker_product(join(screen),X)*join(C.nullspace()))
    assert seed.cols==4 and zero(F.kf*seed)
    V=independent(join([b*seed for b in F.bf]))
    assert V.cols==6 and zero(F.kb*V)
    G=s.SparseMatrix.vstack(*gamma)
    curl=F.p[0]*(3*eye(96)-G*G.T)*s.kronecker_product(join(screen).T,eye(32))*F.fullF
    H=[]; A=[]; T=[]
    for i,j,k in ((0,1,2),(1,2,0),(2,0,1)):
        e=screen[i]
        H.append(met(e*u.T+u*e.T).col_join(Z(165,1)))
        A.append(Z(66,1).col_join(tens([e,*internal_pair])))
        T.append(Z(66,1).col_join(tens([screen[j],screen[k],u])))
    old=[H,A,T]
    coef=Lift(join(H+A+T)).coordinates(D.B*V)
    relations=[join(coef[[i,i+3,i+6],:].T.nullspace()) for i in range(3)]
    assert all(x.shape==(3,1) for x in relations)
    assert all(zero(x-relations[0]) for x in relations)
    P=join(relations[0].T.nullspace())
    assert P.shape==(3,2)
    B=join(H+A+T)*s.kronecker_product(P,eye(3))
    Lift(D.B*V).coordinates(B)
    bc=D.basisB.coordinates(B)
    links=[rank(join([curl*f*bc[:,3*i:3*i+3] for f in F.fb])) for i in range(2)]
    assert links==[4,4]
    return B,[[str(x) for x in row] for row in P.tolist()],links


def test_fibre(D, gb,gf,g2,x,screen,scale):
    P=[0]*11; P[0]=P[x]=s.Integer(scale)
    F=Fiber(D,P,gb,gf,g2)
    G=[sum((D.g[j]*v[j] for j in range(5)),Z(32,32)) for v in screen]
    z=[UNIT[:,j]+I*UNIT[:,j+1] for j in (5,7,9)]
    R1=partner(D,F,(1,-1,-1),screen,z[0],(z[1].conjugate(),z[2].conjugate()),G)
    R2=partner(D,F,(1,1,-1),screen,z[2].conjugate(),(z[0],z[1]),G)
    B1,B2=R1[0],R2[0]
    B=B1.row_join(B2)
    assert rank(B)==12 and zero(F.kb*D.basisB.coordinates(B))
    H,A,T=curl_readout(P)
    vcur=s.SparseMatrix.vstack(*H,*A)*B
    tcur=s.SparseMatrix.vstack(*T)*B
    tensor=[rank(y*B) for y in T]
    tensor_channels=[[rank(y*x) for y in T] for x in (B1,B2)]
    assert rank(vcur)==12 and rank(tcur)==6 and tensor==[3,3]
    assert tensor_channels==[[3,0],[0,3]]
    # Show why the fixed-component Hodge duality in a null chart does not
    # identify local potentials with the original scale at arbitrary p.
    v=s.SparseMatrix.vstack(*H)*B
    assert rank(v)==6
    dual=star5(2)
    phases=[]
    for a in range(2):
        left=T[a]*B; right=dual*H[a]*B
        assert rank(left)==rank(right)==3
        ratio=next(s.cancel(left[i,j]/x) for (i,j),x in sorted(right.todok().items()) if s.expand(x))
        assert zero(left-ratio*right)
        phases.append(str(ratio))
    # p∧i_{e0}G=p0 G on a closed tensor curvature. This readout has
    # the wrong wave normalization unless divided by p0.
    insert=s.SparseMatrix(10,10,{
        (i,EX5[3].index((0,*u))):1 for i,u in enumerate(EX5[2]) if 0 not in u})
    d2=wedge5(P[:5],2)
    for a in range(2):
        assert zero(d2*insert*tcur[10*a:10*a+10,:]-P[0]*tcur[10*a:10*a+10,:])
    # On source two-form curvatures G the parity-odd option sends
    # G to p wedge *G. It always lands in the physical tensor triplet
    # at null p and annihilates exactly the ordinary coclosed triplet.
    i3=interior5(P[:5],3)
    e=i3*d2
    dual_curl=d2*star5(3)*d2
    assert rank(d2)==6
    assert rank(e)==rank(dual_curl)==rank(e.col_join(dual_curl))==3
    assert zero(i3*dual_curl)
    return dict(momentum=list(map(int,P)),basis_partners_in_H_A_T=[R1[1],R2[1]],
        spin32_link_ranks_each=R1[2]+R2[2],one_form_curvature_rank=rank(vcur),
        external_two_form_curvature_rank=rank(tcur),tensor_rank_each_old_flavor=tensor,
        tensor_rank_by_copy_and_output_flavor=tensor_channels,
        two_form_curvature_relative_to_star_metric_curvature=phases,
        arbitrary_source_tensor_curvature_rank=rank(d2),
        parity_odd_source_to_physical_tensor_curvature_rank=rank(dual_curl),
        temporal_chart_potential_requires_dividing_by_p0=int(P[0]))


def main():
    general_symbols()
    D=Data();gb,gf,g2=D.gauge_coefficients()
    one=test_fibre(D,gb,gf,g2,1,[UNIT[:,i] for i in (2,3,4)],1)
    hold=test_fibre(D,gb,gf,g2,2,[-UNIT[:,1],UNIT[:,3],UNIT[:,4]],5)
    assert one['basis_partners_in_H_A_T']==hold['basis_partners_in_H_A_T']
    assert one['two_form_curvature_relative_to_star_metric_curvature']==hold['two_form_curvature_relative_to_star_metric_curvature']
    source=ROOT/'docs/11d-offshell-work/P05'
    pins={
        'p05_doublet_untilted_gravitino-20261202.json':'b21de61929b1acdcbd18ff0a79850bedfd94833c70f466a0a13255d745699a6d',
        'six-paired-gravitino-preflight-20261202.json':'c76ccb8372ed698d424d6a1b5829c99c0ddd3e22259a1321efd07eb46226e03b',
    }
    assert all(sha256((source/n).read_bytes()).hexdigest()==h for n,h in pins.items())
    caps=[dict(num_vectors=4-r,num_two_forms=r,max_one_form_curvature_rank=3*(4-r),
               max_two_form_curvature_rank=3*r) for r in range(5)]
    assert not any(c['max_one_form_curvature_rank']>=12 and c['max_two_form_curvature_rank']>=6 for c in caps)
    print(json.dumps(dict(schema='p05-four-gravitino-partners-locality-v1',inputs=pins,
        cases=[one,hold],source_curvature_rank_caps=caps,
        scope='linear translation- and 5D Lorentz-covariant maps of ordinary potentials, regular on the shell after algebraic auxiliary elimination',
        r1_floor_tensor_rank_deficit=3,
        r1_bound_does_not_require_source_tensor_equation=True,
        other_rank_caps_assume_standard_independent_source_waves=True,
        no_conventional_four_potential_presentation_passes=True),indent=2))

if __name__=='__main__':main()
