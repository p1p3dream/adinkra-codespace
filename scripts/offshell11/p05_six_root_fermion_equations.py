"""Six literal Rarita coefficients vs the once-calibrated reduced native root equations."""
import json
from itertools import combinations
from p05_omega_native_charge_anchor import Frame,flatten
from p05_omega_first_fermion import form,wedge
from p05_six_hyper_slice import s,np,ROOT,bound,formats,sparse,join,zero,coordinates
I=s.I
def calibrate(root_sign=1, energy_sign=1):
    assert root_sign in (1,-1) and energy_sign in (1,-1)
    A=Frame(); e=s.eye(11);z=e[:,5]+root_sign*I*e[:,6];w=e[:,9]-root_sign*I*e[:,10]
    g=list(map(sparse,np.frombuffer(bound('H1760MJ1').read_bytes(),dtype='i1',count=12*1024,offset=16392).reshape(12,32,32)))
    spin=join(((g[5]*g[6]-g[9]*g[10])/2-root_sign*I*s.eye(32)).nullspace())
    U=s.kronecker_product(z.row_join(w),spin); assert U.shape==(352,16)
    assert zero(sum((g[m]*U[32*m:32*m+32,:] for m in range(11)),s.zeros(32,16)))
    def gaugeform(axis):
        m=join([e[:,axis],z,w]);return s.SparseMatrix([0]*66+[m[list(t),:].det() for t in combinations(range(11),3)])
    raw=np.memmap(bound('QGAUGEP1'),dtype='<i4',mode='r',offset=formats['QGAUGEP1']['arrays'][1]['offset'],shape=(11,32,352,231))
    two=form(A.J)
    cubic=join([s.Matrix([4*wedge(two,{1<<i:1}).get(k,0) for k in range(16) if k.bit_count()==3]) for i in range(4)])
    undo=s.diag(cubic.inv(),cubic.inv())
    q=s.eye(8)
    def states(ax,sg,vecaxis):
        A.p=energy_sign*(A.B[0]+sg*A.B[ax])
        old=[];nv=[]
        for axis in (7,vecaxis):
            v=gaugeform(axis)
            for j in range(8):
                out=s.zeros(352,1)
                for (j0,_),c in A.E[:,j].todok().items():
                    for (b,_),x in v.todok().items():
                        col=energy_sign*(raw[0,j0,:,b]+sg*raw[ax,j0,:,b])
                        for n in np.flatnonzero(col):out[int(n)]+=c*x*int(col[n])/6
                old.append(out.applyfunc(s.expand))
                if axis==7:
                    r,_=A.rs(q[:,j])
                    # Sole singlet b with no higher analytic theta coefficient on this null wave.
                    lam=s.Matrix.vstack(*[(y.T*A.p).T for y in r])
                    nv.append(lam.col_join(s.zeros(8,1)))
                else:
                    psi=undo*flatten(A.vector_response(q[:,j],axis))
                    nv.append(s.zeros(8,1).col_join(psi))
        return join(nv),coordinates(U,join(old))
    n1,o1=states(1,1,2); n2,o2=states(1,-1,2)
    N=n1.row_join(n2);O=o1.row_join(o2);piv=list(N.rref()[1]);assert len(piv)==16
    T=O[:,piv]*N[:,piv].inv();assert T.rank()==16 and zero(T*N-O)
    # Independent momentum and distinct vector polarization, no p7 entering this calibration.
    n3,o3=states(2,1,3);assert zero(T*n3-o3)
    return A,U,T,n1.rank(),n2.rank()

def main():
    A,U,T,n1rank,n2rank=calibrate()
    path=bound('EQSUSYP1');rawk=np.memmap(path,dtype='<i2',mode='r',offset=formats['EQSUSYP1']['arrays'][1]['offset'],shape=(11,352,352))
    old=[];native=[]; axes=[0,1,2,3,4,7]
    V=U*T;left=V*(V.H*V).inv()
    for a in axes:
        col=sparse(rawk[a])*V; k=V.H*col
        assert zero(col-left*k)
        old.append(k)
        if a==7:
            n=s.zeros(8).row_join(s.eye(8)).col_join(s.eye(8).row_join(s.zeros(8)))
        else:
            gg=s.diag(A.G[a].T,A.G[a].T);n=s.diag(-I*gg,I*gg)
        native.append(n)
    L=old[0]*native[0].inv();assert L.rank()==16
    rr=[(k-L*n).rank() for k,n in zip(old,native)]
    flipped=(old[-1]+L*native[-1]).rank()
    assert rr==[0]*6 and flipped==16
    print(json.dumps(dict(schema='p05-root-fermion-equation-comparison-v1',
        axes=axes,frame_rank=T.rank(),first_null_state_rank=n1rank,opposite_null_state_rank=n2rank,
        holdout='spatial momentum e2, vector polarization e3',time_equation_map_rank=L.rank(),
        residual_ranks=rr,
        sign_reversed_p7_residual_rank=flipped,
        scope='16 fermionic components on one complex weight, constant invertible equation identification; action pairing not calibrated independently'),indent=2))
if __name__=='__main__':main()
