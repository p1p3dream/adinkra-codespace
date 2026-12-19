"""Complex bilinear opposite-root kinetic shape, not a real Grassmann phase calibration."""
import json
from p05_six_root_fermion_equations import calibrate,I
from p05_six_hyper_slice import s,np,bound,sparse,formats,zero

def main():
    A,U,T,_,_=calibrate(1,1);vp=U*T
    _,Um,Tm,_,_=calibrate(-1,-1);vm=Um*Tm
    # Native component spinor indices are lower: pair with the inverse spin form.
    # Isospin labels are upper. eps_12=+1. Keep the common scalar convention explicit.
    eps=s.Matrix([[0,1],[-1,0]])
    S=s.kronecker_product(eps,A.J.inv()); P=s.diag(S,S)
    vp=s.SparseMatrix(vp.applyfunc(s.expand));vm=s.SparseMatrix(vm.applyfunc(s.expand))
    raw=np.memmap(bound('EQSUSYP1'),dtype='<i2',mode='r',offset=formats['EQSUSYP1']['arrays'][1]['offset'],shape=(11,352,352))
    ratios=[];bad=[]; swapped=[];pairs=[]
    for a in (0,1,2,3,4,7):
        r=sparse(raw[a])
        k=(vm.T*r*vp).applyfunc(s.expand)
        if a<5:
            gg=s.diag(A.G[a].T,A.G[a].T);n=s.diag(-I*gg,I*gg)
        else:n=s.zeros(8).row_join(s.eye(8)).col_join(s.eye(8).row_join(s.zeros(8)))
        target=(P*n).applyfunc(s.expand)
        i,j=next((i,j) for (i,j),v in target.todok().items() if v)
        ratio=s.simplify(k[i,j]/target[i,j])
        ratios.append(str(ratio));bad.append((k-ratio*target).rank())
        # Interchange the test and input roots and reverse the derivative symbol.
        swapped.append((k+(vp.T*(-r)*vm).T).rank())
        pairs.append(target.T==target)
    assert ratios==['-2']*6 and bad==swapped==[0]*6 and all(pairs)
    print(json.dumps(dict(schema='p05-opposite-root-fermion-form-v1',ratios=ratios,
        comparison_residual_ranks=bad,formal_exchange_residual_ranks=swapped,
        native_coefficient_symmetric=pairs,
        scope='paired complex root field embeddings; no independent absolute real-action or positivity claim'),indent=2))
if __name__=='__main__':main()
