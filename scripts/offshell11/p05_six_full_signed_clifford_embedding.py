"""Necessary fixed-arrow Clifford embedding at pure time; one-sided exact modular bound."""
import json
import numpy as np
from p05_doublet_gauge_spin32 import Data, Fiber, Lift

def reduce_matrix(M,p,j):
    out=np.zeros(M.shape,dtype=np.int64)
    for (r,c),v in M.todok().items():
        a,b=v.expand(complex=True).as_real_imag()
        def red(x):return int(x.p)*pow(int(x.q),-1,p)%p
        out[r,c]=(red(a)+j*red(b))%p
    return out

def echelon(A,p,full=False):
    A=A.copy()%p; piv=[]; r=0
    for k in range(A.shape[1]):
        idx=np.flatnonzero(A[r:,k])
        if not len(idx):continue
        t=r+idx[0]; A[[r,t]]=A[[t,r]]
        A[r,k:]=A[r,k:]*pow(int(A[r,k]),-1,p)%p
        targets=np.arange(len(A)) if full else np.arange(r+1,len(A))
        targets=targets[(targets!=r)&(A[targets,k]!=0)]
        A[targets,k:]=(A[targets,k:]-A[targets,k,None]*A[r,k:])%p
        piv.append(k);r+=1
        if r==len(A):break
    return A,piv

def oscillator(p,j):
    qs=[]
    for k in range(4):
        c=np.zeros((16,16),dtype=np.int64)
        for m in range(16):
            if not m>>k&1:c[m|1<<k,m]=(-1)**((m% (1<<k)).bit_count())
        qs += [c+c.T,(c-c.T)*j]
    for i,g in enumerate(qs):
        for k,h in enumerate(qs):
            assert not np.any((g@h+h@g-2*(i==k)*np.eye(16,dtype=np.int64))%p)
    return qs

def measure(f,p,control=False):
    j=next(i for i in range(p) if i*i%p==p-1)
    qs=oscillator(p,j)
    if not control:
        F=np.hstack([reduce_matrix(g,p,j) for g in f])
    else:
        # Known embedding: five copies of each chirality, keeping 44 of 80
        # bosons and all fermions. Both 0 and 15 (or 1 and 14) cover the odd neighbours.
        mats=[np.zeros((80,44),dtype=np.int64) for _ in qs]; start=0
        for u in range(10):
            parity=u%2; e=[i for i in range(16) if i.bit_count()%2==parity]
            o=sorted(set(range(16))-set(e)); n=5 if u<4 else 4
            cols=[e[0],e[-1]]+e[1:n-1]
            for A,g in zip(mats,qs):A[8*u:8*u+8,start:start+n]=2*g[np.ix_(o,cols)]
            start+=n
        F=np.hstack(mats)
    A,piv=echelon(F,p,True); assert len(piv)==80
    free=sorted(set(range(352))-set(piv)); N=np.zeros((352,len(free)),dtype=np.int64)
    N[free,:]=np.eye(len(free),dtype=np.int64); N[piv,:]=-A[:,free]%p
    assert not np.any(F@N%p)
    dims=[]
    for parity in (0,1):
        e=[i for i in range(16) if i.bit_count()%2==parity]
        o=sorted(set(range(16))-set(e))
        # Unknown X: 44 ordinary bosons -> 8 simple bosons. Y on all 80 fermions
        # is determined by Y F=[2 gamma_i X]; its existence is annihilation of N.
        K=sum(np.kron(2*g[np.ix_(o,e)],n.T) for g,n in zip(qs,np.vsplit(N,8)))%p
        _,v=echelon(K,p); dims.append(352-len(v))
    return dict(prime=p,image_of_i=j,arrow_span_rank=len(piv),hom_dimension_upper_bounds=dims,
                maximal_fermion_rank_bound=8*sum(dims))

def main():
    D=Data(); gb,gf,_=D.gauge_coefficients()
    rB,_=Fiber.time_section(D.B,gb[0],D.b0);rF,_=Fiber.time_section(D.F,gf[0],D.f0)
    B=rB[:,list(rB.rref()[1])]; F=rF[:,list(rF.rref()[1])]; L=Lift(F)
    f=[L.coordinates(rF*q[0]*B) for q in D.fb]
    assert all(g.shape==(80,44) for g in f)
    from p05_doublet_gauge_spin32 import eye
    assert D.E.T*D.C*D.g[0]*D.E==4*eye(8)
    cases=[measure(f,p) for p in (1009,1013)]
    ctrl=measure(None,1009,True)
    assert ctrl['hom_dimension_upper_bounds']==[5,5]
    assert ctrl['maximal_fermion_rank_bound']==80
    assert all(c['hom_dimension_upper_bounds']==[2,0] for c in cases)
    print(json.dumps(dict(positive_control=ctrl,schema='p05-full-signed-time-arrow-embedding-v1',
        unknowns_per_chirality=352,required_injective_fermion_dimension=80,cases=cases),indent=2))
if __name__=='__main__':main()
