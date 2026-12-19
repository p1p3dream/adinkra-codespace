"""At pure time, test old inputs on which every proposed new fermion row is silent."""
import json
import numpy as np
from p05_doublet_gauge_spin32 import Data,Fiber,Lift,MTR,EXT,join,rank,eye
from p05_six_full_signed_clifford_embedding import echelon,oscillator,reduce_matrix

def simple_bounds(f,p,exact_r):
    n=f[0].cols; j=next(i for i in range(p) if i*i%p==p-1)
    H=np.hstack([reduce_matrix(x,p,j) for x in f]); A,pc=echelon(H,p,True)
    assert len(pc)==exact_r # no extra kernel relations introduced by reduction
    free=sorted(set(range(8*n))-set(pc)); N=np.zeros((8*n,len(free)),dtype=np.int64)
    N[free,:]=np.eye(len(free),dtype=np.int64);N[pc,:]=-A[:len(pc),free]%p
    assert not np.any(H@N%p)
    qs=oscillator(p,j); dims=[]
    for par in (0,1):
        e=[i for i in range(16) if i.bit_count()%2==par]; o=sorted(set(range(16))-set(e))
        K=sum(np.kron(2*g[np.ix_(o,e)],x.T) for g,x in zip(qs,np.vsplit(N,8)))%p
        _,cols=echelon(K,p);dims.append(8*n-len(cols))
    return dims

def main():
    D=Data();gb,gf,_=D.gauge_coefficients()
    rb,_=Fiber.time_section(D.B,gb[0],D.b0); rf,_=Fiber.time_section(D.F,gf[0],D.f0)
    B=rb[:,list(rb.rref()[1])]; F=rf[:,list(rf.rref()[1])]; L=Lift(F)
    f=[L.coordinates(rf*v[0]*B) for v in D.fb]
    raw=D.B*B; channels=[]
    for j in range(raw.cols):
        keys=set()
        for (i,_),v in raw[:,j].todok().items():
            t=(MTR+EXT[3])[i];degree=sum(k<5 for k in t)
            keys.add(('metric_vector' if i<len(MTR) else 'form_vector') if degree==1 else
                     ('scalar' if degree==0 else 'two_form'))
        assert len(keys)==1;channels.append(keys.pop())
    assert [channels.count(v) for v in ('metric_vector','form_vector','scalar','two_form')]==[8,16,8,12]
    cut={'no_metric_vector':{'metric_vector'},'no_one_form':{'metric_vector','form_vector'},
         'no_two_form':{'two_form'},'no_scalar':{'scalar'}}
    cases={}
    for name,removed in cut.items():
        inds=[k for k,v in enumerate(channels) if v not in removed]
        x=[a[:,inds] for a in f];r=rank(join(x))
        z=[simple_bounds(x,p,r) for p in (1009,1013)]
        assert z[0]==z[1]
        bound=8*sum(z[0]);cases[name]=dict(retained_inputs=len(inds),old_generated_fermions=r,
                simple_map_upper_bounds=z[0],stacked_rank_upper=min(r,bound),fails=bound<r)
    print(json.dumps(dict(schema='p05-silent-input-support-v1',primes=[1009,1013],cases=cases),indent=2))
if __name__=='__main__':main()
