"""Exact contraction test for one positive rank-two H33 on both c=0 tensor detectors."""
from fractions import Fraction
from hashlib import sha256
from math import lcm
from pathlib import Path
import json
import numpy as np
import sympy as s

ROOT=Path(__file__).resolve().parents[2]/'docs/11d-offshell-work/P05'
CORE='p05_doublet_carrier_spin4_complement_rank2_h33'
BOX='six-rank-two-box-20261202.json'
def load_core():
    raw=(ROOT/(CORE+'-20261202.json')).read_bytes()
    assert sha256(raw).hexdigest()=='27b7c483fa22607f880dd2b34eefa0ec9a1345c698011fd2b2f66a2e2de5b102'
    rawmat=(ROOT/(CORE+'_matrix-20261202.json')).read_bytes()
    assert sha256(rawmat).hexdigest()==json.loads(raw)['witness_matrix_sha256']
    return json.loads(rawmat)

def polynomials():
    data=load_core()
    def sparse(n,m,items):
        return s.SparseMatrix(n,m,{(i,j):s.sympify(v) for i,j,v in items})
    A=s.diag(sparse(14,14,data['exact_inverse_S0'][0]),1)
    assert A==A.conjugate().T
    for i in range(2):
        assert sparse(14,14,data['exact_base_S0'][i])*sparse(14,14,data['exact_inverse_S0'][i])==s.eye(14)
    den=lcm(4,*(int(x.q) for u in A.todok().values() for x in u.as_real_imag()))
    def ints(M):
        return np.array(M.tolist(),dtype=object).astype(object)
    Ar=ints((A*den).applyfunc(lambda x:int(x.as_real_imag()[0])))
    Ai=ints((A*den).applyfunc(lambda x:int(x.as_real_imag()[1])))
    Ar=np.vectorize(int,otypes=[object])(Ar); Ai=np.vectorize(int,otypes=[object])(Ai)
    ks=[sparse(14,20,k) for k in data['kraus_14x20'][0]]
    B=s.eye(20)[:,2:14]; B[14:18,0:4]=s.eye(4)
    tau=sparse(20,20,data['input_flavor_swap']); assert tau*B==B
    swap=sparse(14,14,data['detector_output_swap'])
    assert sparse(14,14,data['exact_inverse_S0'][1])==swap*A[:14,:14]*swap.T
    assert all(sparse(14,20,k)==sign*swap*ks[2-i]*tau for i,(k,sign) in enumerate(zip(data['kraus_14x20'][1],(1,-1,1))))
    # For each real parameter store its coefficient in [K0 U, K1 U, K2 U].
    # Last row is conjugate(z), so its Gram contribution is z z†.
    R=np.zeros((6,15,60),dtype=object); I=R.copy()
    for a,K in enumerate(ks):
        for (h,k),v in (K*B).todok().items():
            vr,vi=map(int,v.as_real_imag())
            assert vr+s.I*vi==v
            for b in range(2):
                j=2*a+b; t=2*k+b
                R[j,h,t]=vr; I[j,h,t]=vi; R[j,h,t+24]=-vi; I[j,h,t+24]=vr
    for j in range(6):R[j,14,48+j]=1;I[j,14,54+j]=-1
    AX=Ar@R-Ai@I; AY=Ai@R+Ar@I
    H=[];d=[]
    for imag,indices in [(False,[(j,j) for j in range(6)]),(False,list(zip(*np.triu_indices(6,1)))),(True,list(zip(*np.triu_indices(6,1))))]:
        for i,j in indices:
            a=(R[i].T@AY[j]-I[i].T@AX[j]) if imag else (R[i].T@AX[j]+I[i].T@AY[j])
            H.append(a+a.T); d.append(den//[4,2,4][i//2] if i==j else 0)
    return den,np.array(d,dtype=object),np.array(H,dtype=object)

def eval_numerators(d,H,t,x,cols):
    hx=H@x
    return 2*d*t*t-hx@x, -hx[:,cols]

def verify():
    b=json.loads((ROOT/BOX).read_bytes())
    den,d,H=polynomials()
    t=b['center_den']; m=b['preconditioner_den']; radius=Fraction(b['radius'])
    cols=b['free_indices']; x=np.array(b['center_num'],dtype=object)
    assert len(set(cols))==len(cols)==36 and len(x)==60
    B=np.array(b['preconditioner_num'],dtype=object)
    assert B.shape==(36,36)
    f,j=eval_numerators(d,H,t,x,cols)
    center=Fraction(int(max(abs(B@f))),2*m*den*t*t)
    eye=np.eye(36,dtype=int).astype(object)
    defect=Fraction(int(max(abs(eye*(m*den*t)-B@j).sum(axis=1))),m*den*t)
    pre=Fraction(int(max(abs(B).sum(axis=1))),m)
    hess=Fraction(int(max(abs(H[:,cols,:][:,:,cols]).sum(axis=(1,2)))),den)
    lip=defect+radius*pre*hess
    assert center < radius/2 and lip < Fraction(1,2)
    assert center < Fraction(5,10**56) and lip < Fraction(11,10**10)
    # These strict tests give a unique zero with the other coordinates fixed.
    # In particular z cannot vanish anywhere in the verified box.
    assert max(Fraction(abs(a),t) for a in x[48:])>radius
    print('Exact infinity-norm bounds: center step < r/2, contraction factor < 1/2; r =',radius)
    print('Approximate magnitudes of proved bounds:',float(center),float(lip))
if __name__=='__main__':verify()
