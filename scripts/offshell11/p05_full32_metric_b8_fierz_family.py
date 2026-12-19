#!/usr/bin/env python3
"""Complete frozen-spectator, two-theta one-derivative B8 constructor family."""
from argparse import ArgumentParser
from fractions import Fraction
from itertools import combinations
from pathlib import Path
import json

import numpy as np

import p05_full32_metric_b8_corrected_seed_image as B

S,T,D,P,I=B.S,B.T,B.D,B.P,B.I
RANKS=(0,3,4)
BOUND="bf3b750bd2251a21b9d501756b4156e1d92c0f6c9e3f227abbe40baaca0a659e"


def clifford(s):
    gammas={}
    metrics={}
    all_gam=[]
    all_met=[]
    cg_skew={}
    for k in range(6):
        z=[]
        met=[]
        for ids in combinations(range(11),k):
            g=np.eye(32,dtype=np.int64)
            for j in ids:g=g@s.G[j]
            z.append(g)
            met.append(-1 if 0 in ids else 1)
        gammas[k]=np.asarray(z)
        metrics[k]=np.asarray(met)
        cs=s.C@gammas[k]
        sg=-1 if k in RANKS else 1
        assert np.array_equal(np.transpose(cs,(0,2,1)),sg*cs)
        cg_skew[k]=sg
        all_gam.extend(z)
        all_met.extend(met)
    A=np.asarray(all_gam).reshape(-1,1024)
    assert A.shape==(1024,1024)
    # Signed monomial Clifford words, independent by their Frobenius Gram.
    # The C twist is invertible and the antisymmetric side is exhausted.
    assert np.array_equal(A@A.T,32*np.eye(1024,dtype=np.int64))
    assert sum(len(gammas[k]) for k in RANKS)==496
    pairs=list(combinations(range(32),2))
    i,j=np.array(pairs).T
    Tensors={}
    for k in RANKS:
        a=(s.C@gammas[k])[:,i,j].T*metrics[k]
        # Axes in the output tensor are [theta pair, lambda direction, spectator].
        z=a@gammas[k].reshape(-1,1024)
        Tensors[k]=z.reshape(496,32,32)
    # Exact Fierz binding of the previously tested vector-gamma constructor.
    Cg=s.C@s.G
    vz=np.zeros((496,32,32),dtype=np.int64)
    for g,b,metric in zip(s.G,Cg,metrics[1]):
        vz+=int(metric)*(g[:,j].T[:,:,None]*b[:,i].T[:,None,:]
                         -g[:,i].T[:,:,None]*b[:,j].T[:,None,:])
    M=np.column_stack([Tensors[k].ravel() for k in RANKS])
    # Rational normal equations of a 3-column exact integer matrix.
    V=vz.ravel()
    A=M.T@M
    z=M.T@V
    sol=solve_q(A,z)
    from math import lcm
    den=lcm(*(x.denominator for x in sol))
    nums=[int(x*den) for x in sol]
    assert np.array_equal(M@np.asarray(nums,dtype=np.int64),den*V)
    # Rank-zero orbital tensor Θ(v) * b. The Clifford decomposition of
    # the constructor itself is nonzero; its action on either Φ0 vanishes.
    eye=np.eye(32,dtype=np.int64)
    R0=eye[:,j].T[:,:,None]*s.C[:,i].T[:,None,:]-eye[:,i].T[:,:,None]*s.C[:,j].T[:,None,:]
    nul=solve_q(A,M.T@R0.ravel())
    den0=lcm(*(x.denominator for x in nul))
    assert np.array_equal(M@np.asarray([int(x*den0) for x in nul]),den0*R0.ravel())
    return pairs,Tensors,dict(skew_signs={str(k):sg for k,sg in cg_skew.items()},
             skew_dimensions={str(k):len(gammas[k]) for k in RANKS},
             endomorphism_basis_rank=1024,endomorphism_gram_scalar=32,
             theta_first_pair_count=496,exact_fierz_entries=int(V.size),
             vector_gamma_coefficients=[str(x) for x in sol],
             rank_zero_orbital_coefficients=[str(x) for x in nul])


def solve_q(a,b):
    n=len(a)
    M=[[Fraction(int(x)) for x in row]+[Fraction(int(y))] for row,y in zip(a,b)]
    for i in range(n):
        j=next(j for j in range(i,n) if M[j][i])
        M[i],M[j]=M[j],M[i]
        c=M[i][i];M[i]=[x/c for x in M[i]]
        for j in range(n):
            if j!=i:
                t=M[j][i];M[j]=[x-t*y for x,y in zip(M[j],M[i])]
    return [r[-1] for r in M]


class Family:
    def __init__(self,pairs,tensors):
        K={}
        for rk,op in tensors.items():
            entries={}
            for i,j in pairs:
                mat=op[len(entries)]
                entries[i,j]=[[(int(d),int(mat[d,v])) for d in np.flatnonzero(mat[:,v])] for v in range(32)]
            K[rk]=entries
        self.K=K

    def q0(self,F,W,v):
        out=[0,0,0]
        for a,lam in ((16,1),(18,I)):
            if a in W:continue
            U=tuple(sorted((*W,a)))
            posa=U.index(a)
            for h,k in combinations(range(8),2):
                sign=lam*(-1)**(posa+h+k-1)
                theta=U[h],U[k]
                word=tuple(z for j,z in enumerate(U) if j not in (h,k))
                for col,rk in enumerate(RANKS):
                    for d,c in self.K[rk][theta][v]:
                        out[col]+=sign*c*F(word,d)
        return np.array(out,dtype=np.int64)%P

    def col(self,seed,lab):
        word,u,v=lab
        W=(*word,u+16)
        return self.q0(seed.F,W,v+16) if v is not None else (
            self.q0(seed.F,W,16)+I*self.q0(seed.F,W,18))%P


def kernel_mod(A):
    a=np.array(A,dtype=np.int64).copy()%P
    m,n=a.shape
    piv=[]
    j0=0
    for j in range(n):
        ids=np.flatnonzero(a[j0:,j])
        if not len(ids):continue
        k=j0+int(ids[0])
        a[[j0,k]]=a[[k,j0]]
        a[j0]=a[j0]*pow(int(a[j0,j]),-1,P)%P
        coef=a[:,j].copy();coef[j0]=0
        a=(a-coef[:,None]*a[j0,:])%P
        piv.append(j);j0+=1
        if j0==m:break
    cols=[]
    for j in range(n):
        if j in piv:continue
        x=np.zeros(n,dtype=np.int64);x[j]=1
        for i,k in enumerate(piv):x[k]=-a[i,j]%P
        cols.append(x)
    return np.array(cols,dtype=np.int64).reshape(-1,n).T


def certificate(out,orbital=None):
    if orbital is not None:
        out["clifford"]["rank_zero_orbital_coefficients"]=orbital
    assert out["clifford"]["rank_zero_orbital_coefficients"]==["-1/16","1/16","-1/16"]
    assert out["clifford"]["vector_gamma_coefficients"]==["11/16","5/16","3/16"]
    # h I_n=0 upstairs: b=theta·partial_lambda preserves the Euler
    # degree and b^2=0. The rank-zero orbital family therefore gives one
    # exact relation per seed, not merely two modular relations.
    exact=np.array([[1,0],[-1,0],[1,0],[0,1],[0,-1],[0,1]],dtype=np.int64)
    M=np.asarray(out["chart_M"],dtype=np.int64)
    assert not (M@exact%P).any()
    assert np.array_equal(exact%P,out["modular_ker_JM"])
    assert out["M_minor"]["rank"]==out["JM_minor"]["rank"]==4
    assert out["M_augmented"]["rank"]==5
    assert out["modular_restricted_span_minor"]["rank"]==0
    out.update(characteristic_zero_image_rank=4,characteristic_zero_diagonal_rank=4,
               exact_kernel_columns=exact.tolist(),
               exact_relation_reason="Each column combination is the rank-zero orbital constructor, which annihilates the upstairs h-closed finite comparison Φ0 since b^2=0.",
               vector_gamma_on_actual_seeds="P0+P4/2 before the common -1/4 column normalization",
               image_of_joint_diagonal_kernel_dimension=0,
               separating_chart_row_on_diagonal_preserving_image=7,
               separating_residue=out["corrected_r"][7],
               scope="Characteristic-zero exclusion for the complete frozen-spectator two-theta one-derivative family on these two seeds only.")
    return out


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--workdir",type=Path,required=True)
    x=ap.parse_args()
    x.workdir.mkdir(parents=True,exist_ok=False)
    S.bind()
    f=D.R.DIR/"p05_full32_metric_b8_corrected_seed_image-20261203.json"
    c=D.R.DIR/"p05_full32_metric_top_chart-20261203.json"
    assert D.T.hfile(f)==BOUND and D.T.hfile(c)==S.CHART
    old=json.loads(f.read_text());chart=json.loads(c.read_text())
    st,sy=S.Source(),S.Source()
    B.trace(st)
    pairs,op,fierz=clifford(sy)
    C=Family(pairs,op)
    read=[S.Read(st),S.Read(sy)]
    yy=[]
    for i,s in enumerate(read):
        # -K_rank(v) ∂Phi/4 in common scale 20*DEN; raw read.F is Phi*DEN.
        yy.append(np.asarray([-5*C.col(s,ell)%P for ell in chart["chart_rows"]]))
    M=np.column_stack(yy)
    r=np.array(old["corrected_r"],dtype=np.int64)
    assert np.array_equal(M[:,[0,3]],old["chart_M"])
    coeff=[T.unit(Fraction(x)) for x in fierz["vector_gamma_coefficients"]]
    assert np.array_equal((-4*M[:,3:]@coeff)%P,old["next_independent"]["chart_column"])
    assert not r[:7].any()
    J=M[:7,:]
    ker=kernel_mod(J)
    span=M@ker%P
    def minor(a):
        k,u,v,d=T.minor(a)
        return dict(rank=k,rows=u,cols=v,det=d)
    mr=minor(M);jr=minor(J);sp=minor(span)
    aug=minor(np.column_stack([M,r]))
    spa=minor(np.column_stack([span,r]))
    out=dict(schema="p05-metric-b8-complete-frozen-spectator-constructor-family-v1",
             bound_two_seed_sha256=BOUND,bound_chart_sha256=S.CHART,prime=P,
             common_scale=old["scale"],labels=[(seed,k) for seed in ("trace","transverse") for k in RANKS],
             chart_M=M.tolist(),corrected_r=r.tolist(),J_rows=list(range(7)),clifford=fierz,
             M_minor=mr,JM_minor=jr,M_augmented=aug,modular_ker_JM=ker.tolist(),
             modular_diagonal_preserving_image=span.tolist(),modular_restricted_span_minor=sp,
             modular_restricted_augmented_minor=spa,matrix_sparse_multiply_adds=sum(z.work for z in read))
    (x.workdir/"preliminary.json").write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps(certificate(out),indent=2))


if __name__=="__main__":
    main()
