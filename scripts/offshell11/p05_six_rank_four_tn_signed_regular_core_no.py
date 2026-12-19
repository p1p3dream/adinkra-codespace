"""Common-kernel rank floor at all eight signed regular visible planes."""
import json
from itertools import product
import sympy as s
import numpy as np
import p05_doublet_carrier_rank4_pure_outer_core_generic_no as gm
from p05_doublet_carrier_rank4_aligned_outer_one_octic_lift_no import A,B,MB,Bmat,Hn,Dlt,sf,G,mu,da
from p05_six_rank_four_tn_signed_regular_lifts import OUT,hs
from p05_doublet_carrier_spin4_returns import read
u=hs[-1]; J=Bmat[0][OUT,:].row_join(Bmat[1][OUT,:]).inv()
gram=[]; GG=G.to_Matrix()
for side in sf:
 ks=[xx.extract(range(14),range(2,18)) for xx in side['K']]
 gram.append([[GG*(da(x)*side['Si']*y).to_Matrix()*GG.conjugate().T for y in ks] for x in ks])
atlas,ah=read('six-rank-four-tn-signed-regular-lifts-20261202.json',
              'd20138954b7aa99197119448530ba2ad390fbfcf30de540725b0518c8ce99255')
records=[]
for cc in atlas['cases']:
 sig=cc['sign']
 poly=s.Poly(s.sympify(cc['quartic']),u,domain=s.QQ_I)
 resp=[s.Poly(s.sympify(z),u,domain=s.QQ_I) for z in cc['response']]
 p,ii=1433,542
 assert s.isprime(p) and (ii*ii+1)%p==0 and mu==-s.eye(2)
 gm.P=p
 def roots(im):
    f=s.Poly.from_list([gm.scalar(v,im) for v in poly.all_coeffs()],gens=u,modulus=p)
    rr=[t for t in range(p) if int(f.eval(t))%p==0]
    assert f.degree()==4 and len(rr)==4
    return rr
 rs,ls=roots(ii),roots(-ii)
 old=[[ [gm.mat(xx,ii) for xx in row] for row in gg] for gg in gram]
 def bundle(t,ii):
    red=lambda z:gm.mat(z,ii)
    h=np.array([[gm.poly_at(z.all_coeffs(),t,ii) for z in resp]],dtype='int64')
    w=np.hstack([h,sig*h])@red(J)%p
    g=np.vstack([w[0,:2],w[0,4:6]])
    def solve(M,Z,k):
        b,pi=gm.rref(np.column_stack([M,Z]))
        assert len(pi)==k and max(pi)<M.shape[1]
        v=np.zeros((M.shape[1],Z.shape[1]),dtype='int64')
        v[pi]=b[:k,M.shape[1]:];return v
    me=np.vstack([w@red(MB[0][a][OUT,:]) for a in (0,1)])%p
    beta=solve(g,me,2)
    V=np.zeros((4,16),dtype='int64');V[0,OUT]=w;V[1:3,4:6]=np.eye(2,dtype='int64')
    hpair=np.block([[h,0*h],[0*h,h]])
    M=np.vstack([red(A.row_join(B)),hpair])
    target=np.hstack([V@red(Hn[0][j])+(V[:,4:6]@beta%p)@red(Dlt[0][j]) for j in (0,1)])%p
    sol=solve(M.T,-target.T,7)
    V[:3,6:12]=sol[:6,:3].T
    kn=gm.null(M.T)[0];assert kn.shape==(8,1)
    V[3,6:12]=kn[:6,0];assert len(gm.rref(V)[1])==4
    tables=[]
    for i in (0,1):
        tab=[]
        for j in range(3):
            if j==1:
                g=V[:,4:6]@(red(mu) if i==1 else np.eye(2,dtype='int64')); a=V@red(Bmat[i])
            else:
                off=12*(j//2)+2*i;g=V[:,off:off+2]
                a=V@red(Hn[i][j//2])+V[:,4:6]@beta%p@red(Dlt[i][j//2])
            assert not np.any((a-a[:,:1]@h)%p)
            tab.append(np.hstack([g,a[:,:1]])%p)
        tables.append(np.vstack(tab))
    K=gm.null(np.hstack(tables).T)[0].T
    assert K.shape==(7,12) and all(len(gm.rref(m)[1])==3 for m in tables)
    return V,K
 x=[bundle(t,ii) for t in rs];y=[bundle(t,-ii) for t in ls]
 minors=[]
 for (r,(v,k)),(lroot,(v2,l)) in product(zip(rs,x),zip(ls,y)):
    gg=[np.block([[v@t%p@v2.T%p for t in row] for row in side]) for side in old]
    d=k@(gg[0]-gg[1])%p@l.T%p
    _,cols=gm.rref(d); cols=cols[:4]
    _,rows=gm.rref(d[:,cols].T)
    assert len(rows)==len(cols)==4
    value=gm.det(d[np.ix_(rows,cols)])
    assert value
    minors.append(dict(root=r,adjoint=lroot,rows=rows,cols=cols,det=value))
 records.append(dict(sign=sig,roots=rs,adjoint_roots=ls,common_kernel_dimension=7,minors=minors))
print(json.dumps(dict(atlas=ah,prime=p,i_image=ii,cases=records),indent=2))
