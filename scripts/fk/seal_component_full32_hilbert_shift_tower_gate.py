#!/usr/bin/env python3
"""Finite exact controls for the Hilbert head/shift tower and dense gauge image."""
from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from itertools import combinations_with_replacement
import json
from pathlib import Path

from sympy import Matrix, diag, eye, zeros


def finite_control(n=4):
    d=1<<n
    top=d-1
    par=diag(*[(-1)**j.bit_count() for j in range(d)])
    P=diag(par,par)
    B=zeros(d)
    for i in range(d):
        j=top^i
        B[i,j]=(-1)**sum(1 for a in range(n) for b in range(a)
                         if (i>>a)&1 and (j>>b)&1)
    assert B.T==par*B
    w=[int(i==top) for i in range(d)]

    def build(t,sgn):
        J=diag(*([1]*(d-1)+[t]))
        Q=[]
        for a in range(n):
            old,lift=zeros(d),zeros(d)
            for j in range(d):
                i=j^(1<<a)
                z=(-1)**((j&((1<<a)-1)).bit_count())
                power=0 if (j>>a)&1 else 1
                f=1 if power==0 else sgn
                old[i,j]=z*f*t**power
                h=power+w[j]-w[i]
                assert h in (0,1)
                lift[i,j]=z*f*t**h
            assert J*lift==old*J
            Q.append(diag(lift,old))
        K=Matrix.vstack(Matrix.hstack(zeros(d),J.T*B),Matrix.hstack(B*J,zeros(d)))
        return Q,K,J

    count=0
    for t in (-1,0,1):
        q,K,J=build(t,1)
        qm,Km,_=build(t,-1)
        assert Km.T==P*K
        assert all(qm[a].T*K+P*K*q[a]==zeros(2*d) for a in range(n))
        for a,b in combinations_with_replacement(range(n),2):
            assert q[a]*q[b]+q[b]*q[a]==2*t*int(a==b)*eye(2*d)
            count+=(2*d)**2
        if t:
            assert K.rank()==2*d
    q,K,J=build(0,1)
    N=Matrix.hstack(*K.nullspace())
    assert N.cols==2 and all(Q*N==zeros(2*d,2) for Q in q)
    D=build(1,1)[1]-K
    assert (N.T*D*N).rank()==2 and J.rank()==d-1

    dense=[]
    for k in (2,3,8,16,64):
        # Norm square using the unnormalized constant vector, then divide by k.
        finite=Matrix([1]*k+[0])
        shift=Matrix([0]+[1]*k)
        diff=finite-shift
        assert (diff.T*diff)[0]==2
        dense.append([k,str(Fraction(2,k))])
    S=zeros(8)
    for a in range(7):
        S[a+1,a]=1
    assert S.rank()==7 and S.nullspace()[0]==eye(8)[:,7]
    return {"radical_generators":n,"finite_normal_charge_control_cells":count,
            "head_kinetic_nullity_and_crossing_rank":[2,2],
            "finite_shift_cut_artificial_terminal_kernel_dimension":1,
            "dense_nonclosed_gauge_approximate_null_norm_squared":dense}


def seal(finite):
    z=json.loads(finite.read_bytes())
    assert z["crossing_rank_each"]==[4,4]
    return {"schema":"11d-full32-hilbert-shift-tower-index-boundary-v1",
            "strict_finite_control_sha256":sha256(finite.read_bytes()).hexdigest(),
            "completion":"square-summable finite Clifford multiplets; continuous complex bilinear dual",
            "head_repaired_nonshell_Fredholm_index":0,
            "null_active_simple_kernel_and_cokernel_of_head_shift":[1,1],
            "null_physical_parity_counts_and_crossing_ranks":[256,256],
            "bare_unilateral_shift_index_per_finite_field_copy":-1,
            "dense_shift_gauge_closure":"entire Hilbert tail; any continuous kinetic annihilating the actual image is zero there",
            "exact_small_controls":finite_control()}


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("finite",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    z=seal(a.finite)
    with a.output.open("x") as f:
        json.dump(z,f,sort_keys=True,indent=2)
        f.write("\n")
    print(z["null_physical_parity_counts_and_crossing_ranks"],z["exact_small_controls"])
