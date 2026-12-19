"""Reconstruct the common inverse metric from nine fixed flavor probes at rank three."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
from p05_doublet_carrier_spin4_complement_extended16 import bind, entries
from p05_doublet_carrier_spin4_returns import da
from p05_doublet_gauge_spin32 import s
from p05_doublet_carrier_rank3_saturated import hblocks, pivcore
from p05_six_silent_one_form_exact import dm


def projector(T):
    # A positive multiple of the orthogonal projector onto ker T (2 x 3).
    g=T*da(T); I=dm(s.eye(3)); det=g.det();trace=sum(g.to_dok().get((i,i),g.domain.zero) for i in range(2))
    if det:
        dg=dm(g.to_Matrix().adjugate())
        Z=I.scalarmul(det)-da(T)*dg*T
    elif trace:
        Z=I.scalarmul(trace)-da(T)*T
    else:
        Z=I
    assert (T*Z).is_zero_matrix and Z==da(Z) and not Z.is_zero_matrix
    return Z


def tr(A):
    return sum((A.to_dok().get((i,i),A.domain.zero) for i in range(A.shape[0])),A.domain.zero)


def rayleigh(L,H,v):
    E=dm(s.diag(v,v,v))
    Z=projector(L*E)
    denom=tr(Z*dm(s.diag(s.Rational(1,4),s.Rational(1,2),s.Rational(1,4)))*Z)
    assert denom.x>0 and not denom.y
    return L.domain.to_sympy(tr(Z*da(E)*H*E*Z)/denom)


def recover(L,H):
    vec=[s.eye(3)[:,j] for j in range(3)]
    diag=[rayleigh(L,H,v) for v in vec]; X=s.diag(*diag)
    for j,k in ((0,1),(0,2),(1,2)):
        a=rayleigh(L,H,vec[j]+vec[k])-diag[j]-diag[k]
        b=rayleigh(L,H,vec[j]+s.I*vec[k])-diag[j]-diag[k]
        X[j,k]=(a-s.I*b)/2;X[k,j]=s.conjugate(X[j,k])
    return dm(X)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--out',type=Path,required=True); args=ap.parse_args()
    sf,_,_,refs=bind()
    U=dm(s.SparseMatrix(20,3,{(i,j):((i+3*j+1)**3%17-8)+s.I*((2*i+j+2)**2%19-9)
                              for i in range(2,18) for j in range(3)}))
    X=dm(s.Matrix([[2,1+s.I,0],[1-s.I,0,s.I],[0,-s.I,3]]))
    # Exercise all three 2x3 channel ranks, including identically zero.
    assert [projector(dm(s.eye(2,3)[:k,:].col_join(s.zeros(2-k,3)))).rank() for k in range(3)]==[3,2,1]
    derived=[]
    for side in sf:
        A=side['L'].extract([14,15],list(range(14)))
        Q=[(A*k-e)*U for k,e in zip(side['K'],side['Z'])]
        L=Q[0].hstack(*Q[1:]);N=pivcore(L)
        V=[k*U for k in side['K']];V=V[0].hstack(*V[1:])
        # This added Hermitian term vanishes on ker L. The probes must recover X.
        B=hblocks(X)+da(L)*L
        assert recover(L,B)==X and (da(N)*(B-hblocks(X))*N).is_zero_matrix
        H=da(V)*side['Si']*V
        candidate=recover(L,H)
        residual=da(N)*(H-hblocks(candidate))*N
        derived.append(dict(regression_metric=entries(candidate),regression_residual_rank=residual.rank()))
    out=dict(source=refs,probes='e_i; e_i+e_j, e_i+i e_j for each i<j',control=derived,
             scope='For any fixed saturated U these probes give its only possible Hermitian X, not proof it solves the square. Check the full compressed residual, signature, and partner. Reference U is a regression control only.')
    blob=(json.dumps(out,indent=2)+'\n').encode()
    args.out.write_bytes(blob);print(sha256(blob).hexdigest())

if __name__=='__main__':
    main()
