"""Local split gauge maps for the doubled old partner potentials."""
from hashlib import sha256
from itertools import combinations, product
import json

from p05_doublet_gauge_spin32 import (
    EXT, I, ROOT, UNIT, Z, bound, eye, gauge, join, met, np, rank, s, sparse, tens, zero,
)


def diag(*a):
    return s.SparseMatrix.diag(*a)


def left(U):
    rr=list(U.T.rref()[1])
    assert len(rr)==U.cols
    pick=s.SparseMatrix(len(rr),U.rows,{(j,i):1 for j,i in enumerate(rr)})
    R=U[rr,:].inv()*pick
    assert R*U==eye(U.cols)
    return R


def pwedge(p):
    m=len(p)
    return s.SparseMatrix(m*(m-1)//2,m,{
        (j,b):p[a] for j,(a,b) in enumerate(combinations(range(m),2)) if p[a]}
        |{(j,a):-p[b] for j,(a,b) in enumerate(combinations(range(m),2)) if p[b]})


def literal(axis):
    h,a,f,g2=gauge(UNIT[:,axis])
    return diag(h,a),Z(11,11).col_join(g2),f


def data(axes,sp,slice_pair):
    u=[UNIT[:,5]+I*UNIT[:,6],UNIT[:,9]-I*UNIT[:,10]]
    u2=UNIT[:,7]+I*UNIT[:,8]
    if slice_pair:
        w=[(u2.conjugate(),u[1]),(u[0],u2)]
    else:
        w=[(UNIT[:,8],x) for x in u]
    U=join(u)
    H=join([met(UNIT[:,a]*x.T+x*UNIT[:,a].T) for x in u for a in axes])
    A=join([tens([UNIT[:,a],*x]) for x in w for a in axes])
    T=join([tens([UNIT[:,a],UNIT[:,b],x]) for x in u for a,b in combinations(axes,2)])
    L=join([tens(x) for x in w]+[tens([UNIT[:,a],x]) for x in u for a in axes])
    # Ordering: h_+,h_-,a_+,a_-,B_+,B_- and their parameters.
    J0=diag(H,A.row_join(T)); J1=diag(U,L); J2=U
    FV=s.kronecker_product(UNIT[:,list(axes)],sp); FE=sp
    P0,P1,P2,PV,PE=map(left,(J0,J1,J2,FV,FE))
    summary={'boson_chain_dims':[J0.cols,J1.cols,J2.cols],
             'fermion_chain_dims':[FV.cols,FE.cols],'coefficient_checks':{}}
    m=len(axes)
    for axis in axes:
        d1,d2,df=literal(axis); p=eye(m)[:,axes.index(axis)]
        g=diag(p,p,p,p,pwedge(p),pwedge(p))
        h=Z(4,2).col_join(diag(p,p))
        f=s.kronecker_product(p,eye(8))
        assert zero(d1*J1-J0*g) and zero(P0*d1-g*P1)
        assert zero(d2*J2-J1*h) and zero(P1*d2-h*P2)
        assert zero(df*FE-FV*f) and zero(PV*df-f*PE)
        assert zero(P2*UNIT[:,axis])  # no signed scalar-stage input
        assert zero(g*h)
        assert rank(g)==2*m+2 and rank(h)==2 and rank(f)==8
        summary['coefficient_checks'][axis]={
            'rank_d1_even':rank(g),'rank_d2_even':rank(h),'rank_d1_odd':rank(f)}
    return (J0,J1,J2,FV,FE),(P0,P1,P2,PV,PE),summary


def extract_space(C,U):
    R=left(C)
    assert zero(C*R*U-U)


def main():
    lam=bound('H1760MJ1').read_bytes()
    g=list(map(sparse,np.frombuffer(lam,dtype='i1',count=11*1024,offset=16392).reshape(11,32,32)))
    js=[g[a]*g[a+1] for a in (5,7,9)]
    S=[]
    for signs in ((1,-1,-1),(1,1,-1)):
        q=join(s.SparseMatrix.vstack(*(a-l*I*eye(32) for a,l in zip(js,signs))).nullspace())
        assert q.cols==4
        S.append(q)
    sp=join(S)
    assert rank(sp)==8
    old,pair,d5=data((0,1,2,3,4),sp,True)
    sat,paired,d6=data((0,1,2,3,4,7),sp,False)
    # The sixth gauge coefficient, acting on the fixed fifth-axis
    # complex, measures the exact missing coordinate directions.
    k1,k2,kf=literal(7)
    add=(k1*old[1],k2*old[2],kf*old[4])
    inds=(0,1,3)
    extra=[rank((eye(old[j].rows)-old[j]*pair[j])*a) for j,a in zip(inds,add)]
    assert extra==[14,2,8]
    for j,a in zip(inds,add):
        z=old[j].row_join(a)
        extract_space(sat[j],z); extract_space(z[:,list(z.rref()[1])],sat[j])
        assert rank(z)==sat[j].cols
    assert sat[2]==old[2] and sat[4]==old[4]
    pins={
      'p05_doublet_four_partner_locality-20261202.json':'9ebaa64d786e47906e375dcb868884825d5618fae9446508f9a3e8a19e34ab80',
      'p05_doublet_gauge_spin32-20261202.json':'131190516197d35f0693614886b4757e0af18244b8ae98902cd2d375dfeada1a'
    }
    path=ROOT/'docs/11d-offshell-work/P05'
    assert all(sha256((path/k).read_bytes()).hexdigest()==v for k,v in pins.items())
    print(json.dumps(dict(schema='p05-old-partner-local-gauge-chain-v1',input_digests=pins,slice=d5,extension=d6,
        fixed_slice_additional_dimensions_p7={'even_fields':extra[0],'even_parameters':extra[1],'odd_fields':extra[2]},
        minimal_constant_saturation_exact=True,
        no_inverse_momenta=True,
        scope='split old gauge complexes; no action, wave duality or supersymmetry claimed for enlarged potentials'),indent=2))

if __name__=='__main__':main()
