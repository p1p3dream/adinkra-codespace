"""Exact evaluation of all simple maps on the silent scalar + two-form slice."""
import json
from sympy.polys.matrices import DomainMatrix
from sympy import QQ_I, I, kronecker_product, Matrix, SparseMatrix, eye, zeros
from p05_doublet_gauge_spin32 import Data,Fiber,Lift,MTR,EXT,join,rank,zero

def dm(A):return DomainMatrix.from_Matrix(SparseMatrix(A)).convert_to(QQ_I)
def piv(A):return list(dm(A).rref()[1])
def ns(A):return dm(A).nullspace().to_Matrix().T

def measure(mode):
    D=Data();gb,gf,_=D.gauge_coefficients()
    rb,_=Fiber.time_section(D.B,gb[0],D.b0); rf,_=Fiber.time_section(D.F,gf[0],D.f0)
    B=rb[:,piv(rb)]; Y=rf[:,piv(rf)]; raw=D.B*B
    ix=[i for i,t in enumerate(MTR+EXT[3]) if sum(k<5 for k in t)==1]
    if mode=='pure_metric':ix=list(range(len(MTR),raw.rows))
    elif mode=='pure_three_form':ix=list(range(len(MTR)))
    else:assert mode=='no_one_form'
    U=B*ns(raw[ix,:]); n=U.cols
    assert n=={'no_one_form':20,'pure_metric':12,'pure_three_form':32}[mode]
    f=[Lift(Y).coordinates(rf*a[0]*U) for a in D.fb]
    return evaluate_arrows(f)

def evaluate_arrows(f):
    assert len(f)==8 and all(a.shape==f[0].shape for a in f)
    n=f[0].cols
    H=join(f); pc=piv(H); N=ns(H)
    r=len(pc);assert zero(H*N) and N.shape==(8*n,8*n-r)
    qs=[]
    for k in range(4):
        a=SparseMatrix(16,16,{(m|1<<k,m):(-1)**((m%(1<<k)).bit_count()) for m in range(16) if not m>>k&1})
        qs.extend([a+a.T,I*(a-a.T)])
    for i,a in enumerate(qs):
        for j,b in enumerate(qs):assert zero(a*b+b*a-2*int(i==j)*eye(16))
    Xs=[];Ys=[];counts=[]
    for parity in (0,1):
        e=[m for m in range(16) if m.bit_count()%2==parity]; o=sorted(set(range(16))-set(e))
        c=[2*q[o,e] for q in qs]
        K=sum((kronecker_product(a,N[n*i:n*(i+1),:].T) for i,a in enumerate(c)),zeros(8*N.cols,8*n))
        kern=ns(K);counts.append(kern.cols)
        for col in range(kern.cols):
            X=kern[:,col].reshape(8,n); C=join([a*X for a in c])
            # Y on the independent image columns H[:,pc]; factorization needs C N=0.
            assert zero(C*N)
            Xs.append(X);Ys.append(C[:,pc])
    odd=rank(Matrix.vstack(*Ys)); even=rank(Matrix.vstack(*Xs))
    return n,r,counts,odd,even

def main():
    n,r,counts,odd,even=measure('no_one_form')
    assert (n,r,counts,odd,even)==(20,72,[18,24],64,16)
    print(json.dumps(dict(schema='p05-silent-all-oneform-exact-v1',field='Q(i)',ordinary_inputs=20,
        generated_odd=72,exact_simple_map_dimensions=counts,stacked_odd_rank=odd,stacked_even_rank=even,
        unseen_generated_odd=72-odd,scope='one-sided maps on the restricted input at pure time only'),indent=2))

if __name__=='__main__':main()
